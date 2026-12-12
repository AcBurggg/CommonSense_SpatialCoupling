# One-way probes (lead's quick experiments, 2026-11-17)

*Layout (2026-11-23): this note and the probe code `modq_probe.cpp` are in `oneway/theory/`; the result files named below (`probe{1,2,3,5}.jsonl`) are in `raw/` of that folder, and the scripts of the folder are in `runs/` (commands are run from there). The probe runs are in `runs/probe1.sh`, `probe2.sh`, `probe3.sh` and `probe5.sh`, one script for each result file; each script gives the seed of its run (seed 1, 2, 3 and 5), and each line of a result file carries the other options. Development runs and logs were removed after a review, so a name marked not kept is not in the folder.*

Idea under test: Alice sends every counter of `M 1_A` **modulo q, raw** (`log2 q` bits per counter,
no entropy coder, no BCH patch). Bob computes `y = (M1_B - M1_A) mod q = M x mod q` and runs a
modulo-aware sum-product BP. `q = 2` is binary LDPC syndrome decoding of a Bernoulli(d/n) source;
it is the extreme case of the paper's own "statistical truncation" (Appendix C.2), with the decoder
made aware of the modulus instead of a BCH patch for outliers.

Probe: `modq_probe.cpp` (flooding BP, exact check update through a DFT over Z_q; q = 2 fast path).
Cost = `l * log2(q) + 64` bits (64-bit set hash). LB = `log2 C(n, d)`.

Small scale, n = 101000, d = 1000 (12 trials each unless noted):

| q | matrix | k | smallest l/d that decodes | cost / LB | file |
|---|---|---|---|---|---|
| 2 | uniform | 3 | 13 (12/12); 12 fails | 1.62 | probe1.jsonl |
| 2 | uniform | 4 | 12 (12/12); 11.5 10/12; 11 fails | 1.49 | probe1, probe3 |
| 2 | uniform | 5 | 12 (12/12); 11.5 6/12 | 1.49 | probe1, probe3 |
| 2 | uniform | 6 | 13 (12/12); 12 4/12 | 1.62 | probe1 |
| 2 | coupled, w = 0.10 | 5 | 11 (9/12); 10.5 fails after 1500 iterations | ~1.37 | probe2.jsonl |
| 2 | coupled, w = 0.05 | 5 | 11 (1/12) | - | probe2.jsonl |
| 4 | uniform, damp 0.5 | 8 | fails at 6.0 and 6.5 | - | probe5.jsonl |
| 4 | coupled, w = 0.10, damp 0.5 | 8 | 5.5 (5/6); 5.0 fails | ~1.37 | probe5.jsonl |

For reference (sc_study/REPORT.md): integer counters + coupled BP need l = 5.0d at this scale (1.38x with
an ideal entropy coder, 1.72x with CommonSense's coder) and l = 4.4d at paper scale (1.28x / 1.56x).

Other findings:
- Undamped BP on mod-4 counters diverges (more wrong decisions than d); use damping 0.5.
- Asymptotic necessary condition for q = 2: `l * H2(p_odd) >= LB`, `p_odd = (1 - exp(-2 k d / l)) / 2`.
  That gives l >= 8.75d (k=5), 8.45d (k=6), 8.23d (k=8), i.e. 1.08x / 1.045x / 1.017x LB in the
  bulk of a coupled chain, before the boundary cost. For regular LDPC ensembles the MAP threshold
  is known to sit within a few percent of this bound, so a coupled binary sketch can in principle
  approach ~1.05x at large scale.
- A collision-entropy (first-moment) bound `l * H_2(Y mod q) >= LB` suggests the MAP threshold of
  integer counters at k = 8 is around 3.6-3.8d, not the 3.0d counting bound.
- **Gaussian elimination finish does not rescue a stuck uncoupled BP** (probe3.jsonl): below the
  BP threshold, 60-500 of the 1000 true elements are ranked outside the 0.9*l most-likely-one
  candidates, so an ordered-statistics / information-set finish has no error-free basis.
  Lower k ranks better than higher k at the same l.
