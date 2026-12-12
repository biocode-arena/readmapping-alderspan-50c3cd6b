#include "core.hpp"
#include "long.hpp"
#include "short.hpp"

#include <cerrno>
#include <cstdio>
#include <cstring>
#include <condition_variable>
#include <dlfcn.h>
#include <exception>
#include <filesystem>
#include <fstream>
#include <memory>
#include <optional>
#include <sched.h>
#include <mutex>
#include <sys/wait.h>
#include <unistd.h>

namespace alder {
namespace {

std::vector<std::string> split(std::string_view row, char delimiter) {
    std::vector<std::string> fields;
    size_t first = 0;
    for (size_t last = row.find(delimiter); last != std::string_view::npos;
         last = row.find(delimiter, first)) {
        fields.emplace_back(row.substr(first, last - first));
        first = last + 1;
    }
    fields.emplace_back(row.substr(first));
    return fields;
}

struct Manifest {
    std::string technology;
    std::vector<std::string> files;
    explicit Manifest(const std::filesystem::path& path) {
        std::ifstream file(path);
        std::string header, row;
        if (!std::getline(file, header) || !std::getline(file, row)) {
            throw std::runtime_error("cannot read manifest " + path.string());
        }
        if (!header.empty() && header.back() == '\r') header.pop_back();
        if (!row.empty() && row.back() == '\r') row.pop_back();
        const auto fields = split(row, '\t');
        if (header != "sample\ttech\tfiles" || fields.size() != 3) {
            throw std::runtime_error("invalid manifest");
        }
        technology = fields[1];
        if (technology != "illumina" && technology != "ont" && technology != "hifi") {
            throw std::runtime_error("unknown technology " + technology);
        }
        for (const auto& name : split(fields[2], ',')) files.push_back((path.parent_path() / name).string());
        if (files.size() != (paired() ? 2U : 1U)) throw std::runtime_error("incorrect FASTQ count");
    }
    bool paired() const { return technology == "illumina"; }
};

// The usual platform zlib ABI avoids a development-header dependency.
// A Python gzip subprocess is available when libz is absent at runtime.
struct GzipApi {
    void* handle = nullptr;
    void* (*open)(const char*, const char*) = nullptr;
    int (*buffer)(void*, unsigned) = nullptr;
    int (*read)(void*, void*, unsigned) = nullptr;
    int (*close)(void*) = nullptr;
    GzipApi() {
        handle = dlopen("libz.so.1", RTLD_LOCAL | RTLD_NOW);
        if (!handle) return;
        open = reinterpret_cast<decltype(open)>(dlsym(handle, "gzopen"));
        buffer = reinterpret_cast<decltype(buffer)>(dlsym(handle, "gzbuffer"));
        read = reinterpret_cast<decltype(read)>(dlsym(handle, "gzread"));
        close = reinterpret_cast<decltype(close)>(dlsym(handle, "gzclose"));
    }
    bool available() const { return open && read && close; }
    ~GzipApi() { if (handle) dlclose(handle); }
};

class FastqInput {
    static constexpr size_t buffer_size = 1 << 20;
    std::string path;
    const GzipApi& zlib;
    void* gz = nullptr;
    FILE* plain = nullptr;
    pid_t subprocess = -1;
    std::unique_ptr<char[]> data{new char[buffer_size]};
    size_t at = 0, end = 0;
    std::string ignored;

    bool fill() {
        at = 0;
        if (gz) {
            const int count = zlib.read(gz, data.get(), buffer_size);
            if (count < 0) throw std::runtime_error("cannot decompress " + path);
            end = unsigned(count);
        } else {
            end = std::fread(data.get(), 1, buffer_size, plain);
            if (std::ferror(plain)) throw std::runtime_error("cannot read " + path);
            if (!end && subprocess > 0) {
                int status = 0;
                pid_t result;
                do result = waitpid(subprocess, &status, 0); while (result < 0 && errno == EINTR);
                subprocess = -1;
                if (result < 0 || !WIFEXITED(status) || WEXITSTATUS(status) != 0) {
                    throw std::runtime_error("cannot decompress " + path);
                }
            }
        }
        return end > 0;
    }

    bool line(std::string& output) {
        output.clear();
        do {
            if (at == end && !fill()) return !output.empty();
            const char* first = data.get() + at;
            const auto* newline = static_cast<const char*>(std::memchr(first, '\n', end - at));
            if (newline != nullptr) {
                output.append(first, newline);
                at = size_t(newline - data.get()) + 1;
                if (!output.empty() && output.back() == '\r') output.pop_back();
                return true;
            }
            output.append(first, end - at);
            at = end;
        } while (true);
    }

public:
    FastqInput(std::string file, const GzipApi& api) : path(std::move(file)), zlib(api) {
        if (path.ends_with(".gz") && api.available()) {
            gz = api.open(path.c_str(), "rb");
            if (gz && api.buffer) api.buffer(gz, 256 << 10);
        } else if (path.ends_with(".gz")) {
            int fds[2];
            if (pipe(fds) != 0) throw std::runtime_error("cannot open decompressor pipe");
            subprocess = fork();
            if (subprocess == 0) {
                close(fds[0]);
                if (dup2(fds[1], STDOUT_FILENO) < 0) _exit(125);
                close(fds[1]);
                const char* script = "import gzip, shutil, sys\n"
                    "with gzip.open(sys.argv[1], 'rb') as source:\n"
                    "    shutil.copyfileobj(source, sys.stdout.buffer, 1048576)\n";
                execlp("python3", "python3", "-c", script, path.c_str(), static_cast<char*>(nullptr));
                _exit(127);
            }
            close(fds[1]);
            if (subprocess >= 0) plain = fdopen(fds[0], "rb");
            if (!plain) close(fds[0]);
        } else {
            plain = std::fopen(path.c_str(), "rb");
        }
        if (!gz && !plain) throw std::runtime_error("cannot open " + path);
    }

    ~FastqInput() {
        if (gz) zlib.close(gz);
        if (plain) std::fclose(plain);
        if (subprocess > 0) {
            while (waitpid(subprocess, nullptr, 0) < 0 && errno == EINTR) {}
        }
    }

    bool next(Read& read) {
        if (!line(read.name)) return false;
        if (read.name.empty() || read.name[0] != '@' ||
            !line(read.bases) || !line(ignored) || ignored.empty() || ignored[0] != '+' ||
            !line(read.quality) || read.quality.size() != read.bases.size()) {
            throw std::runtime_error("invalid FASTQ record in " + path);
        }
        const size_t name_end = read.name.find_first_of(" \t");
        if (name_end != std::string::npos) read.name.resize(name_end);
        read.name.erase(0, 1);
        for (char& base : read.bases) base = "ACGTN"[base_codes[uint8_t(base)]];
        return true;
    }
};

// One bounded producer lets the two paired FASTQ streams inflate concurrently.
class MateStream {
    static constexpr int slots = 3;
    static constexpr int block_size = 512;
    std::array<std::vector<Read>, slots> buffered;
    FastqInput& input;
    std::mutex mutex;
    std::condition_variable changed;
    bool done = false, stopped = false;
    uint64_t written = 0, read = 0;
    size_t next_read = 0;
    std::exception_ptr error;
    std::thread producer;

    void run() {
        try {
            for (;;) {
                std::unique_lock lock(mutex);
                changed.wait(lock, [&] { return stopped || written - read < slots; });
                if (stopped) return;
                auto& batch = buffered[written % slots];
                lock.unlock();
                batch.resize(block_size);
                int count = 0;
                for (; count < block_size; ++count) if (!input.next(batch[count])) break;
                batch.resize(count);
                lock.lock();
                if (count) ++written;
                done = count < block_size;
                lock.unlock();
                changed.notify_all();
                if (count < block_size) return;
            }
        } catch (...) {
            std::lock_guard lock(mutex);
            done = true;
            error = std::current_exception();
            changed.notify_all();
        }
    }

public:
    explicit MateStream(FastqInput& source) : input(source), producer([this] { run(); }) {}
    ~MateStream() {
        {
            std::lock_guard lock(mutex);
            stopped = true;
        }
        changed.notify_all();
        producer.join();
    }

    bool next(Read& dest) {
        if (next_read == 0) {
            std::unique_lock lock(mutex);
            changed.wait(lock, [&] { return read < written || done; });
            if (read == written) {
                if (error) std::rethrow_exception(error);
                return false;
            }
        }
        auto& batch = buffered[read % slots];
        std::swap(dest, batch[next_read++]);
        if (next_read == batch.size()) {
            std::lock_guard lock(mutex);
            ++read;
            next_read = 0;
            changed.notify_all();
        }
        return true;
    }
};

class SamOutput {
    const Reference& ref;
    FILE* file;
public:
    SamOutput(const std::string& path, const Reference& reference)
        : ref(reference), file(std::fopen(path.c_str(), "wb")) {
        if (!file) throw std::runtime_error("cannot open SAM output " + path);
        std::setvbuf(file, nullptr, _IOFBF, 1 << 20);
        std::string header("@HD\tVN:1.6\tSO:unsorted\n");
        for (const auto& c : ref.contigs) {
            header += "@SQ\tSN:" + c.name + "\tLN:";
            number(header, c.end - c.begin);
            header += '\n';
        }
        write(header);
    }

    ~SamOutput() { if (file) std::fclose(file); }

    void write(const std::string& chunk) {
        if (std::fwrite(chunk.data(), 1, chunk.size(), file) != chunk.size()) {
            throw std::runtime_error("cannot write SAM output");
        }
    }

    void close() {
        const int status = std::fclose(file);
        file = nullptr;
        if (status) throw std::runtime_error("cannot close SAM output");
    }

    void record(std::string& out, std::string_view name, const Alignment& a,
                const Alignment* mate = nullptr, bool first = false, bool proper = false) const {
        int flag = 0;
        if (!a.valid()) flag |= 4;
        if (a.reverse) flag |= 16;
        if (mate) {
            if (name.ends_with("/1") || name.ends_with("/2")) name.remove_suffix(2);
            flag |= 1 | (first ? 64 : 128);
            if (proper) flag |= 2;
            if (!mate->valid()) flag |= 8;
            if (mate->reverse) flag |= 32;
        }
        out.append(name);
        out += '\t';
        number(out, flag);
        out += '\t';
        if (a.valid()) {
            const auto& c = ref.contigs[a.contig];
            out += c.name;
            out += '\t';
            number(out, a.begin - c.begin + 1);
            out += '\t';
            number(out, a.mapq);
            out += '\t';
            for (auto [len, op] : a.cigar.operations()) {
                number(out, len);
                out += op;
            }
            out += '\t';
        } else {
            out += "*\t0\t0\t*\t";
        }
        if (mate && mate->valid()) {
            const auto& c = ref.contigs[mate->contig];
            out += a.contig == mate->contig ? "=" : c.name;
            out += '\t';
            number(out, mate->begin - c.begin + 1);
            out += '\t';
            int length = 0;
            if (a.valid() && a.contig == mate->contig) {
                length = std::max(a.end, mate->end) - std::min(a.begin, mate->begin);
                if (a.begin > mate->begin || (a.begin == mate->begin && !first)) length = -length;
            }
            number(out, length);
        } else {
            out += "*\t0\t0";
        }
        out += "\t*\t*\n";
    }
};

using ReadPair = std::array<Read, 2>;

template<class MateInput>
bool read_pair(FastqInput& first, MateInput& second, ReadPair& item) {
    const bool got_first = first.next(item[0]), got_second = second.next(item[1]);
    if (got_first != got_second) throw std::runtime_error("paired FASTQs have different record counts");
    return got_first;
}

InsertModel calibrate(const Reference& ref, const SeedIndex& index,
                      const SeedIndex* contexts, const std::vector<ReadPair>& pairs, int threads) {
    const InsertModel initial;
    std::vector<int> observations(pairs.size(), 0);
    parallel_for(threads, [&](int id) {
        PairMapper mapper(ref, index, contexts, initial);
        for (size_t i = id; i < pairs.size(); i += threads) {
            const auto pair = mapper.map(pairs[i][0], pairs[i][1]);
            const auto& a = pair.mates[0];
            const auto& b = pair.mates[1];
            if (pair.proper && std::min(a.mapq, b.mapq) >= 30) {
                const int distance = a.reverse ? a.end - b.begin : b.end - a.begin;
                observations[i] = distance;
            }
        }
    });
    observations.erase(std::remove(observations.begin(), observations.end(), 0), observations.end());
    return InsertModel::fit(std::move(observations));
}

int run(const std::string& fasta, const std::string& manifest_path, const std::string& sam, int threads) {
    const Manifest manifest(manifest_path);
    const Reference reference(fasta);
    const bool paired = manifest.paired();
    const bool hifi = manifest.technology == "hifi";
    const SeedIndex index(reference, hifi ? 19 : 17, paired ? 7 : 9, threads);
    std::unique_ptr<SeedIndex> contexts;
    if (paired && index.needs_context(reference.bases.size())) {
        contexts = std::make_unique<SeedIndex>(reference, index, threads);
    }
    const GzipApi api;
    const int subprocesses = api.available() ? 0 :
        int(std::count_if(manifest.files.begin(), manifest.files.end(),
                          [](const auto& name) { return name.ends_with(".gz"); }));
    const int available = std::max(1, threads - subprocesses);
    if (available + subprocesses > threads) {
        cpu_set_t inherited, limited;
        CPU_ZERO(&limited);
        if (sched_getaffinity(0, sizeof inherited, &inherited) == 0) {
            int allowed = 0;
            for (int i = 0; i < CPU_SETSIZE && allowed < threads; ++i) {
                if (CPU_ISSET(i, &inherited)) {
                    CPU_SET(i, &limited);
                    ++allowed;
                }
            }
            if (allowed) sched_setaffinity(0, sizeof limited, &limited);
        }
    }
    FastqInput first(manifest.files.front(), api);
    std::unique_ptr<FastqInput> second;
    std::vector<ReadPair> sample;
    InsertModel model;
    if (paired) {
        second = std::make_unique<FastqInput>(manifest.files.back(), api);
        for (int i = 0; i < 2048; ++i) {
            ReadPair pair;
            if (!read_pair(first, *second, pair)) break;
            sample.push_back(std::move(pair));
        }
        model = calibrate(reference, index, contexts.get(), sample, available);
    }

    SamOutput output(sam, reference);
    std::mutex input_mutex, output_mutex;
    std::atomic<bool> failed{false};
    std::exception_ptr error;
    size_t sample_at = 0;
    const int batch_size = paired ? 384 : 24;
    std::optional<MateStream> stream;
    if (paired && subprocesses == 0 && available >= 4) stream.emplace(*second);
    parallel_for(available - int(stream.has_value()), [&](int) {
        try {
            std::vector<ReadPair> batch(batch_size);
            std::string chunk;
            chunk.reserve(64 * 1024);
            PairMapper short_mapper(reference, index, contexts.get(), model);
            LongMapper long_mapper(reference, index, hifi);
            while (!failed.load(std::memory_order_relaxed)) {
                int count = 0;
                {
                    std::lock_guard lock(input_mutex);
                    for (; count < batch_size; ++count) {
                        if (sample_at < sample.size()) {
                            batch[count] = std::move(sample[sample_at++]);
                        } else if (paired) {
                            const bool got = stream ? read_pair(first, *stream, batch[count])
                                                    : read_pair(first, *second, batch[count]);
                            if (!got) break;
                        } else if (!first.next(batch[count][0])) {
                            break;
                        }
                    }
                }
                if (count == 0) break;
                chunk.clear();
                for (int i = 0; i < count; ++i) {
                    const auto& [one, two] = batch[i];
                    if (paired) {
                        auto pair = short_mapper.map(one, two);
                        const auto& [a, b] = pair.mates;
                        output.record(chunk, one.name, a, &b, true, pair.proper);
                        output.record(chunk, two.name, b, &a, false, pair.proper);
                    } else {
                        output.record(chunk, one.name, long_mapper.map(one));
                    }
                }
                std::lock_guard lock(output_mutex);
                output.write(chunk);
            }
        } catch (...) {
            failed.store(true, std::memory_order_relaxed);
            std::lock_guard lock(output_mutex);
            if (!error) error = std::current_exception();
        }
    });
    if (error) std::rethrow_exception(error);
    output.close();
    return 0;
}

}  // namespace
}  // namespace alder

int main(int argc, char** argv) {
    if (argc != 5) {
        std::fputs("usage: alder-map <ref.fa> <manifest.tsv> <out.sam> <threads>\n", stderr);
        return 2;
    }
    try {
        int threads = 0;
        const std::string_view value(argv[4]);
        auto parsed = std::from_chars(value.data(), value.data() + value.size(), threads);
        if (parsed.ec != std::errc{} || parsed.ptr != value.data() + value.size() || threads < 1) {
            throw std::runtime_error("threads must be a positive integer");
        }
        return alder::run(argv[1], argv[2], argv[3], threads);
    } catch (const std::exception& error) {
        std::fprintf(stderr, "AlderSpan: %s\n", error.what());
        return 1;
    }
}
