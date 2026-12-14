# A proposed lower bound on core outputs of an odd perfect number

Manuscript and computational supplement for independent review · December 2026

**Jonathan H. Berger — project initiator and corresponding contact.** Developed using OpenAI ChatGPT/Codex; contributions are detailed below. Please use GitHub Issues for correspondence about the public review.

**Public review release (v1.0-review).** This is an AI-assisted proposed computer-assisted proof, not an independently peer-reviewed or certified theorem. Critical review of the mathematics, code, and historical priority is invited. Please use GitHub Issues for specific objections, counterexamples, reproduction results, or relevant prior literature. In particular, independent full reproduction of Computational Lemma 4 and review of its search bounds are welcome.

The proposed theorem says that every hypothetical odd perfect number has at least eight edges leaving its core prime-power components. Section 1 defines the core, the edge count D, and edge multiplicity. The existence question remains open.

## Contributions and priority

Jonathan H. Berger posed the problem, directed the exploration, requested a manuscript for independent review, and supplied a critique for revision. OpenAI ChatGPT/Codex developed the proposed argument, wrote and ran the verification programs, drafted the manuscript, and revised it in response to that critique. A subsequent ChatGPT referee report supplied the LTE verifier and the alternative argument in Lemma 7.

This project claims priority, subject to earlier equivalent work, for the specific formulation of the core-output bound D ≥ 8 in Theorem 1 and the computer-assisted argument presented here. The dated manuscript records that claim. Historical precedence and the validity of the proposed proof remain open to independent review.

## Citation

Berger, Jonathan H. (2026). *A proposed lower bound on core outputs of an odd perfect number*. Public review release v1.0-review, December 6, 2026. Proposed computer-assisted proof; developed using OpenAI ChatGPT/Codex. See the contributions statement for the division of roles.

## Licensing

- **Computational source code** (the `code/` directory, `verify.py`, and `reproduce.sh`): [MIT License](LICENSE-CODE).
- **Manuscript and LaTeX source** (`manuscript.pdf` and `manuscript.tex`): [Creative Commons Attribution 4.0 International (CC BY 4.0)](LICENSE-MANUSCRIPT). Canonical license: <https://creativecommons.org/licenses/by/4.0/>.

Attribution: Jonathan H. Berger (2026). These licenses apply only to the extent that copyright or other applicable rights exist and are held by the licensor. Third-party materials and dependencies retain their own terms. The AI contribution statement and qualified priority claim remain unchanged. The mathematical results themselves are not made proprietary by these licenses.

## How to review the argument

1. Read Equation (1) and Lemmas 2 and 3. They reduce the problem to a short list of integer cases and constrain the divisor sum of a source outside the core.
2. Compare the bounds in Computational Lemma 4 with the two families of local searches below. The scope of the bound matters. A source through the cutoff can have a target larger than the cutoff. The fixed-source search allows this.
3. Use Section 4 to reduce Table 1 to four cases. Computational Lemma 5 treats the case with two ordinary cores. Section 6 treats the other three cases, using Lemma 6 and Computational Lemma 7 for the last two.
4. Check both the mathematical bounds and their translation to integer loops. The replay implementations share mathematical premises with the main implementations. Agreement between them checks aspects of implementation, and an external review of these premises is still needed.

The shorter proof of Lemma 7 uses lifting the exponent. Run `python3 code/independent_lemma7.py` to reproduce the referee-supplied alternative search. Its output is in logs/independent_lemma7.log. The modular-search implementations below give a second method.

## Files and corresponding claims

| Manuscript item | Main implementation | Replay or check |
| --- | --- | --- |
| Tables 1–3 and the witnesses in Section 6 | Case enumeration, prime lists and witness checks in `verify.py` | Comparison with the arithmetic logs |
| Lemma 4, fixed source | `code/batch.cpp` | `code/audit_batch.cpp` |
| Lemma 4, fixed target | `code/targets.cpp` | `code/audit_targets.cpp` |
| Lemma 4, arithmetic checks | `code/root_boundaries.cpp` | `code/check_collision_filters.cpp` |
| Lemma 5, twice-square obstruction | `code/square.cpp` | `code/square_replay.cpp` |
| Lemma 7, paired valuations at k = 10 | `code/pairs.cpp` | `code/pair_replay.cpp` |
| Lemma 7, paired valuations at k = 11 | `code/pairs11.cpp` | `code/pairs11_replay.py` |

The editable source is `manuscript.tex`. The reference PDF is `manuscript.pdf`. The `logs/` directory contains the expected outputs. The archive includes all inputs needed for the searches. To build the paper, run `pdflatex manuscript.tex` twice in a standard TeX Live installation with Latin Modern and the packages listed in the preamble.

## Quick check

From the extracted directory, run the following with standard Python 3.8 or newer.

```sh
python3 verify.py
```

This checks the saved outputs (including the integer-root boundary test), regenerates the case tuples and unit-target lists, verifies the small Euler witnesses, and checks counts and the level-10 normalized digest. It should report 30 initial parameter tuples, 21 after the square tests, four after source counting, and zero surviving candidates in the numerical tests. It reads precomputed logs. To recompute the searches themselves, use the next command.

## Recompute the searches

Use a 64-bit Linux environment with Bash, Python 3.8 or newer, g++ with C++17 and OpenMP support, and GMP C/C++ development headers and libraries. The C++ sources assume a 64-bit `long`. Leave assertions enabled in C++ and Python. Allow several GB of RAM for the largest fixed-source search.

```sh
bash reproduce.sh rerun
```

The script first builds and runs the integer-root boundary test, then builds the search executables, runs the primary and replay versions for all five levels, writes new logs and binaries to `rerun/`, then checks those logs. It defaults to two OpenMP threads. Use `OMP_NUM_THREADS=1 bash reproduce.sh rerun` to reduce concurrent memory use. The final log checker sorts fixed-source records because parallel scheduling can change their order. The supplied `logs/` are preserved when using the command shown above.

## Reading the output

- Each fixed-source record contains, in order, the base prime, the inclusive upper bound on the length, the number of prime lengths visited, the number excluded by a proper divisor, the number of multiplicity-one tests, the number of higher-multiplicity tests, the number requiring an exact root test, and the number left unresolved. The level-10 source output is split at base 10,000 into two files per implementation.
- A fixed-target line beginning with `single` lists the source, length, and target. Its final summary counts unit targets, higher-multiplicity candidates passing the initial bounds and congruence, exact-root fallbacks, and unresolved candidates.
- The square-test summary gives the number of source bases, the number of prime-length pairs visited, and survivors. The valuation tests count ordered base pairs and lengths. The two cutoff strategies send different numbers of triples to exact arithmetic. Table 4 lists those totals separately.
- To check the integrity of the original extracted files on Linux, run `sha256sum -c SHA256SUMS` before editing or rebuilding them.

## Arithmetic audit requested in review

Computational Lemma 4 calls GMP's integer `mpz_root` on the positive integer power in both the fixed-source and fixed-target programs, including their replays. The result is the floor. The subsequent equality is evaluated with GMP integers. The following boundary test exercises exact powers and their immediate neighbors over six degrees and five base sizes.

```sh
g++ -O2 -std=c++17 code/root_boundaries.cpp -lgmpxx -lgmp -o /tmp/opn_root_boundaries
/tmp/opn_root_boundaries
```

For Lemma 7, the k = 10 C++ implementations use moduli below 100,000,000 and 400,000,000 respectively. In the prime-gap replay, two reduced residues are multiplied and a reduced residue is added, so the intermediate is below M squared. The k = 11 C++ recurrence multiplies its residue by q < 2048 before adding one. Here M < 2048 × 1,000,000, so the intermediate is below 2048 squared × 1,000,000. Each bound fits a signed 64-bit long. The larger k = 11 block modulus occurs in Python, whose integer multiplication is arbitrary precision, including before reduction modulo M.

The following command sequence repeats the three native valuation searches with undefined-behavior checks, including signed overflow, then checks the Python replay. Run from the extracted package directory.

```sh
build=$(mktemp -d)
set -e
for name in pairs pair_replay pairs11; do
    g++ -O2 -std=c++17 -fopenmp -fsanitize=undefined -fno-sanitize-recover=undefined \
        "code/$name.cpp" -lgmpxx -lgmp -o "$build/$name"
    OMP_NUM_THREADS=2 "$build/$name" > "$build/$name.log"
    diff "logs/$name.log" "$build/$name.log"
done
python3 code/pairs11_replay.py > "$build/pairs11_replay.log"
diff logs/pairs11_replay.log "$build/pairs11_replay.log"
```


## Modular cross-check for Lemma 7

For k = 10, the main block search takes the first power of A at least 10,000. The replay advances geometric sums through consecutive prime lengths with a modulus at least 20,000. Both switch to the long-length filter at h = 23. For k = 11, the main test takes the first power at least 1,000,000 and applies the filter from h = 23. Its Python replay uses a block search with threshold 100,000,000 and h = 29. In each case 3M/2 is below the minimum possible q to the power h−2 when the filter is applied. Shorter lengths are checked directly. The LTE verifier uses neither block search nor this choice of modulus.

## Fresh release run

The release logs come from newly built executables. The reproduction folder records the compiler and GMP versions, commands, exit status, coverage per level, and exact output digests for the earlier and fresh runs. The fixed-source runs for each implementation cover 33,334 + 326 + 341 + 14 + 4 = 34,019 base records. Output order can vary with scheduling. Each fresh log was compared to the previous one after sorting the lines. The full fixed-source and fixed-target rerun, both square tests, all modular valuation tests and the separate LTE check are represented in the released logs. The driver used fail-fast execution: a nonzero return from a search would have stopped it, so the successful process exit establishes zero exit status for each completed search.

The two fixed-source implementations use the same mathematical bounds. Reproducing their numerical outputs leaves the mathematical proof and historical priority available for independent review.


The supplementary check_collision_filters.cpp builds against each fixed-source implementation. For every odd witness prime through 251 it compares a selection of modular exclusion decisions with independently enumerated images. Its exponents include odd composites. It also compares geometric-sum residues to directly constructed GMP targets, including targets much larger than the source cutoff. Each build checked 340,424 field decisions and 240 exact target residues. These arithmetic checks complement the full base enumeration.


## Public release preparation

The mathematical content of the December 6 reviewed manuscript, mathematical search implementations, and original search logs are unchanged. The public manuscript and LaTeX source now identify Jonathan H. Berger as project initiator and corresponding contact, and include matching PDF metadata. The repository includes `CITATION.cff` for attribution. The public release adds the integer-root boundary test to `reproduce.sh` and its expected output to `logs/root_boundaries.log`; `verify.py` now checks that output. The 90 boundary checks were freshly executed during release preparation. The original full-run command trace and digests in `reproduction/` remain historical records of that earlier run, not a new full execution of the public-release driver. The top-level SHA256SUMS covers the current release files.

For GitHub, upload the contents of the extracted `core-outputs-review/` directory to the repository root, including the hidden `.gitattributes` and `.gitignore` files. The attributes file preserves the archived byte sequences for checksum verification. Run `sha256sum -c SHA256SUMS` on the clean checkout before editing or rebuilding. A full rerun of the revised driver was not performed during release preparation.
