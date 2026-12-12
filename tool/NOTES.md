# AlderSpan 0.1.0

## Algorithm

### Reference index

AlderSpan builds a strand-aware hash index of canonical DNA minimizers for each run. It uses a reversible permutation of the two-bit k-mer codes to order the minimizers. Both orientations share occurrence lists, with one strand bit per position. All tied minima are retained. Ambiguous bases and contig breaks reset the rolling k-mer scan. Workers scan separate sections of the reference and then sort independent hash buckets. The final tables use open addressing and position-sorted lists.

When enough short-seed occurrences belong to high-copy buckets, the Illumina path also indexes exact 31-base contexts whose smallest short seed has more than 40 occurrences. The secondary table stores a compact fingerprint and a position list. Candidate contexts are checked against the actual sequence at each position.

### Illumina

The short-read mapper uses 17-base seeds in seven-k-mer windows. A fast path probes disjoint query windows for globally unique minimizers that agree on a location. It accepts an ungapped placement with at most two mismatches when the number of agreeing windows exceeds the mismatch count. The general path votes on candidate start positions and orientations using minimizer hits. It groups nearby diagonals to accommodate small indels and ranks candidate groups by support and read coverage. The extension stage uses SIMD Hamming counts on well-supported ungapped placements and bit-vector semiglobal edit distance when a gapped placement is plausible. It reconstructs CIGARs for the selected gapped placements with a bounded unit-edit wavefront traceback. On reads with close alternatives or weak support, it checks exact 31-base contexts for additional candidate loci.

The first 2,048 input pairs provide estimates of the fragment length median and dispersion. Paired hypotheses join inward-facing placements on the same contig and combine the mate edit costs with a robust fragment-length penalty. Low base qualities provide limited tie-breaking credit for ungapped candidate mismatches. When pair placement is weak, the mapper searches around the expected positions of missing or suspect mates. Those local searches can use high-copy seeds as well as a semiglobal search of the whole window.

Short-read MAPQ uses the score margin to the best hypothesis that moves the read. Support and edit count adjust that margin. MAPQ 20 and above require an aligned exact 31-base word that occurs once in the reference across both strands. Either mate can supply that evidence for a proper pair. Proof checks walk exact runs in the selected CIGAR and compare alternate occurrences of a seed guaranteed to be present within the word. A verified word can also raise confidence on close hypotheses if the selected placement has a positive score margin.

### ONT and HiFi

Long reads use 17-base seeds for ONT and 19-base seeds for HiFi, each with a nine-k-mer window. The mapper groups anchors by contig and strand and chains them using a bounded search of earlier anchors. Chains reward newly covered query bases and penalize drift between the reference and query distances. The extension stage merges consecutive exact blocks, aligns gaps with a unit-edit wavefront, and uses anchored extension or soft clipping at each end. If a gap exceeds the extension budget, the mapper keeps the strongest contiguous segment. Long-read MAPQ uses the score separation between the best chain and a different locus, adjusted for aligned coverage. When the chain scores are close, the mapper extends both and compares their aligned lengths and edit counts.

All stages run on the CPU. Mapping workers reuse per-thread buffers. At higher thread counts an input worker can decompress the second FASTQ concurrently with mapping and first-mate decompression.

## Workflow

- `build.sh` compiles `core.cpp`, `align.cpp`, `short.cpp`, `long.cpp`, and `main.cpp` into `alder-map` beside the scripts. The corresponding headers declare shared structures and mapping interfaces.
- `run.sh <ref.fa> <manifest.tsv> <out.sam> <threads>` invokes the compiled program. `main.cpp` reads `tech` and the relative FASTQ paths from the single manifest row. It parses the reference through `core.cpp` and reads the two Illumina FASTQs in matching order or a single ONT or HiFi FASTQ. Gzip decoding uses the system zlib ABI when available, with Python's gzip module as a fallback.
- `core.cpp` constructs the index in memory. `short.cpp` fits the fragment-length model and maps and rescues paired reads. `long.cpp` chains and extends long reads. Both use the alignment primitives in `align.cpp`. `main.cpp` writes a SAM header and one primary record per read, with mate fields for paired libraries. The SAM uses `*` for SEQ and QUAL to keep output compact.
- `tool.json` declares separate CPU DNA profiles for Illumina, ONT, and HiFi.

## References

- Michael Roberts et al. (2004), *Reducing storage requirements for biological sequence comparison*. Minimizer indexing. [Bioinformatics](https://doi.org/10.1093/bioinformatics/bth408)
- Gene Myers (1999), *A fast bit-vector algorithm for approximate string matching based on dynamic programming*. Bit-vector edit distance. [Journal of the ACM](https://doi.org/10.1145/316542.316550)
- Santiago Marco-Sola et al. (2021), *Fast gap-affine pairwise alignment using the wavefront algorithm*. Wavefront extension by diagonal. AlderSpan uses unit edit costs. [Bioinformatics](https://doi.org/10.1093/bioinformatics/btaa777)

## Development results

The supplied yeast set has 300,000 Illumina read pairs. I measured from the invocation of the mapper through completed SAM output, including index construction and decompression. The measurements used eight threads and GNU time on the development host. The official scorer used the supplied development truth.

| Development version | Wall time | Peak RSS | F1 |
| --- | ---: | ---: | ---: |
| First complete mapper | 1.58 s | 79,228 KiB | 0.978556 |
| 31-base context search | 1.61 s | 80,596 KiB | 0.978589 |
| Prefetched lookups and faster edit scoring | 1.52 s and 1.50 s | 81,152 and 80,608 KiB | 0.978589 |
| Concurrent mate input and broader local rescue | 1.58 s and 1.58 s | 79,108 and 80,328 KiB | 0.978707 |
| Base-quality tie breaks and reweighted fragment prior | 1.74 s | 81,776 KiB | 0.978785 |
| Ungapped shortcut and reusable reverse-complement buffers | 1.45 s and 1.40 s | 80,148 and 80,980 KiB | 0.978785 |
| Early unique-seed probe with 19-base seeds | 1.44 s and 1.42 s | 80,180 and 79,768 KiB | 0.978785 |
| 17-base seed experiment | 1.41 s | 80,656 KiB | 0.978909 |
| 17-base seeds with link-time optimization | 1.86 s and 1.69 s | 80,832 and 81,616 KiB | 0.978909 |
| Submitted build | 1.47 s, 1.42 s, and 1.40 s | 81,076, 81,280, and 80,968 KiB | 0.978909 |

The submitted build keeps the 17-base seeds for Illumina and uses the regular optimized compile. Shortening the seeds improved recall while leaving runtime close to the prior measurements. Link-time optimization increased runtime on this host.

| Submitted build metric | Result |
| --- | ---: |
| Best MAPQ threshold | 9 |
| Precision at the best threshold | 99.9441% |
| Recall at the best threshold | 95.9203% |
| Wrong among reads reported at MAPQ 30 or above | 0.00160% |
| Mapped | 99.9913% |
| Pairs correct and flagged proper | 97.1037% |
| Recognized input reads | 600,000 |
| Unknown and duplicate primary records | 0 |

For a separate observed-31-base audit, I counted canonical 31-mers across all contigs of the supplied reference. In the first 50,000 yeast fragments, I considered both mates eligible if either contained a reference-unique word wholly inside its supplied true interval, on its true strand. Of 94,112 eligible reads, 94,061 were correct at MAPQ 20 or above. Of 5,888 unresolved reads, 12 were reported at MAPQ 20 or above. This is a stratification of the supplied yeast data. The audited 17-base experiment and the submitted build produced identical SAM records after sorting.

The ONT and HiFi paths each passed 24 functional checks for primary-record integrity, CIGAR query consumption, strand, and at least 0.5 origin overlap. Those checks used windows from the supplied FASTA with deterministic edits and covered both strands and reference window lengths from 500 to 94,000 bases. The one-thread and eight-thread runs on the supplied Illumina reads produced identical SAM records after sorting. The undefined-behavior check covered the supplied FASTQs and both long-read functional inputs.

ONT and HiFi benchmark accuracy, runtime and peak RAM were not measured because the development set supplies only Illumina libraries. Hidden-set results and direct comparisons with competitor executables were not measured because those datasets and builds were unavailable. GPU utilization was not measured because the implementation runs on CPU.

### Development commands

These commands ran from the writable `work/` directory. The historical SAMs were generated with the corresponding source revisions in the table.

```bash
mapper/build.sh
/usr/bin/time -f 'wall=%e user=%U sys=%S maxrss_kib=%M' mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv baseline.sam 8
PYTHONPATH=.. python3 -c "from score import score_run; print(score_run('../dev/mini', 'baseline.sam', '../dev/mini', 0))"
/usr/bin/time -f 'wall=%e user=%U sys=%S maxrss_kib=%M' mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv context.sam 8
perf record -q -F 997 -o context.perf.data -- mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv /dev/null 8
perf report --stdio --no-children -i context.perf.data --percent-limit 1.2
PYTHONPATH=.. python3 -c "from score import score_run; print(score_run('../dev/mini', 'context.sam', '../dev/mini', 0))"
/usr/bin/time -f 'wall=%e user=%U sys=%S maxrss_kib=%M' mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv optimized.sam 8
/usr/bin/time -f 'wall=%e user=%U sys=%S maxrss_kib=%M' mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv optimized-repeat.sam 8
PYTHONPATH=.. python3 -c "from score import score_run; print(score_run('../dev/mini', 'optimized.sam', '../dev/mini', 0))"
/usr/bin/time -f 'wall=%e user=%U sys=%S maxrss_kib=%M' mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv pipeline.sam 8
/usr/bin/time -f 'wall=%e user=%U sys=%S maxrss_kib=%M' mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv pipeline-repeat.sam 8
PYTHONPATH=.. python3 -c "from score import score_run; print(score_run('../dev/mini', 'pipeline.sam', '../dev/mini', 0))"
/usr/bin/time -f 'wall=%e user=%U sys=%S maxrss_kib=%M' mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv quality.sam 8
PYTHONPATH=.. python3 -c "from score import score_run; print(score_run('../dev/mini', 'quality.sam', '../dev/mini', 0))"
/usr/bin/time -f 'wall=%e user=%U sys=%S maxrss_kib=%M' mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv shortcut.sam 8
/usr/bin/time -f 'wall=%e user=%U sys=%S maxrss_kib=%M' mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv shortcut-repeat.sam 8
PYTHONPATH=.. python3 -c "from score import score_run; print(score_run('../dev/mini', 'shortcut.sam', '../dev/mini', 0))"
/usr/bin/time -f 'wall=%e user=%U sys=%S maxrss_kib=%M' mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv probe.sam 8
/usr/bin/time -f 'wall=%e user=%U sys=%S maxrss_kib=%M' mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv probe-repeat.sam 8
PYTHONPATH=.. python3 -c "from score import score_run; print(score_run('../dev/mini', 'probe.sam', '../dev/mini', 0))"
g++ -std=c++20 -O3 -DNDEBUG -march=native -pthread -Wall -Wextra -I mapper mapper/core.cpp mapper/align.cpp mapper/short.cpp mapper/long.cpp -x c++ <(sed 's/paired || hifi ? 19 : 17/hifi ? 19 : 17/' mapper/main.cpp) -x none -ldl -o mapper/variant-17
/usr/bin/time -f 'wall=%e user=%U sys=%S maxrss_kib=%M' mapper/variant-17 ../dev/mini/ref.fa ../dev/mini/manifest.tsv seeds17.sam 8
PYTHONPATH=.. python3 -c "from score import score_run; print(score_run('../dev/mini', 'seeds17.sam', '../dev/mini', 0))"
```

The first two final timing commands and the scoring command were also run with `-flto` in `build.sh` before repeating them with the submitted flags.

```bash
mapper/build.sh
/usr/bin/time -f 'wall=%e user=%U sys=%S maxrss_kib=%M' mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv final.sam 8
/usr/bin/time -f 'wall=%e user=%U sys=%S maxrss_kib=%M' mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv final-repeat.sam 8
/usr/bin/time -f 'wall=%e user=%U sys=%S maxrss_kib=%M' mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv final-third.sam 8
PYTHONPATH=.. python3 -c "from score import score_run; print(score_run('../dev/mini', 'final.sam', '../dev/mini', 0))"
cmp <(LC_ALL=C sort final.sam) <(LC_ALL=C sort seeds17.sam)
mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv final-single.sam 1
cmp <(LC_ALL=C sort final.sam) <(LC_ALL=C sort final-single.sam)
mapper/run.sh ../dev/mini/ref.fa ont-check.tsv ont-check.sam 8
mapper/run.sh ../dev/mini/ref.fa hifi-check.tsv hifi-check.sam 8
g++ -std=c++20 -O1 -g -D_GLIBCXX_ASSERTIONS -fsanitize=undefined -fno-sanitize-recover=undefined -march=native -pthread mapper/core.cpp mapper/align.cpp mapper/short.cpp mapper/long.cpp mapper/main.cpp -ldl -o mapper/alder-check
mapper/alder-check ../dev/mini/ref.fa ../dev/mini/manifest.tsv /dev/null 8
mapper/alder-check ../dev/mini/ref.fa ont-check.tsv /dev/null 8
mapper/alder-check ../dev/mini/ref.fa hifi-check.tsv /dev/null 8
```

### Long-read functional input preparation

The following command ran before the ONT and HiFi checks.

```bash
python3 - <<'PYTHON'
from pathlib import Path
import gzip
import random

pieces = {}
for line in Path('../dev/mini/ref.fa').read_text().splitlines():
    if line.startswith('>'):
        name = line[1:].split()[0]
        pieces[name] = []
    else:
        pieces[name].append(line)
contigs = {name: ''.join(lines) for name, lines in pieces.items()}
lengths = (500, 1150, 7600, 12700, 41000, 94000)
complement = str.maketrans('ACGT', 'TGCA')
for tech, rate in [('ont', .042), ('hifi', .007)]:
    rng = random.Random(913)
    rows = []
    with gzip.open(f'{tech}-check.fastq.gz', 'wt') as fastq:
        for i in range(24):
            n = lengths[i % len(lengths)]
            while True:
                name, sequence = rng.choice(list(contigs.items()))
                if len(sequence) < n + 200:
                    continue
                start = rng.randrange(100, len(sequence) - n - 100)
                piece = sequence[start:start+n]
                if set(piece) == set('ACGT'):
                    break
            strand = '-' if i % 2 else '+'
            if strand == '-':
                piece = piece.translate(complement)[::-1]
            query = []
            for base in piece:
                r = rng.random()
                if r < rate * .37:
                    continue
                if r < rate * .77:
                    query.append(rng.choice('ACGT'))
                elif r < rate:
                    base = rng.choice('ACGT'.replace(base, ''))
                query.append(base)
            bases = ''.join(query)
            read = f'r{i+1}'
            fastq.write(f'@{read}\n{bases}\n+\n{"I"*len(bases)}\n')
            rows.append(f'{read}\t{name}\t{start}\t{start+n}\t{strand}\t{len(bases)}\n')
    Path(f'{tech}-check.tsv').write_text('sample\ttech\tfiles\ncheck\t'+tech+'\t'+tech+'-check.fastq.gz\n')
    Path(f'{tech}-check.expected').write_text(''.join(rows))
PYTHON
```

The validator parsed each primary record with `score.parse_record` and checked its CIGAR against the input length and its reference span against the interval written in the expected file.

## Limits

Candidate counts, repetitive seed expansions, rescue distances, chain predecessors, and extension budgets are bounded. A heavily diverged locus, a repeat with many equally plausible copies, or a read with a long unanchored region can remain unresolved. Long reads receive one primary placement, so a read spanning a rearrangement can have a clipped primary segment. The short-read pairing model expects an inward-facing library with one predominant insert distribution. Each invocation handles one DNA library as specified in the manifest. The index currently supports concatenated reference coordinates below 1 GiB, including padding. MAPQ is a placement-ranking heuristic.
