# Independent replay

Use a new extraction on Linux with Bash, GNU coreutils and CPython 3.12.16 or a compatible interpreter. Keep assertions enabled. Run from the root. Install the two dependencies in an isolated environment outside the source tree. No optimizer, private inputs, network service or precomputed floating-point block table is needed for the proof.

```bash
sha256sum -c SHA256SUMS
python -m venv ../monopole-env
source ../monopole-env/bin/activate
python -m pip install -r requirements.txt
bash verification/all.sh > ../replay.log 2>&1 && echo PASS
```

Read the exit status as well as the log. The complete check can take tens of minutes. The first two scripts audit support, rational path transport, row counts and selected limits. The subsequent stages may be run separately with `bash verification/run.sh STAGE` and finally `bash verification/legacy.sh`. Running the stages concurrently changes timings. check_output.txt contains captured output by stage, including clock-dependent statistics.

| Stage | Certified or diagnostic task |
|---|---|
| primary, fourier | Order 19 last interval, ordinary domain and signed SS band. Both checks are needed for the split proof. |
| prior | Axial 0.93, mixed 0.95, polynomial paths to 1.06038 with two arithmetic constructions, projector and recurrence tests |
| prior1, prior2 | Two reconstructions on the path ending at 1.085 |
| nine | Order-nine finite-jet supports. Use the complete and fullalt passes for true blocks. |
| positive, alternate | Orders eleven and thirteen with independent radial implementations and full-block error allowances |
| signed | Dimensional consistency tests, two scalar interval checks, scalar point checks and depth ablation |
| legacy | Redundant 0.91 proof and additional early interval checks |

The two implementations share mathematical hypotheses, data and some orchestration. They do not constitute machine formalization. Search trials and hardware-dependent timings in the paper are historical observations. The verification recipe checks final witnesses without repeating optimization. The four depth sums should be 968, 184, 78 and 50. Rounding of printed diagnostics never determines acceptance. File extend6.py would overwrite extend.json if run manually. The audit instead tests the polynomial identity without writing.

To typeset, run `cd submission && tectonic PC-8547-Final-Technical-Note.tex`. Tectonic requires its TeX resources in cache or an initial download. Keep references.bib next to the TeX file. Tectonic invokes BibTeX with the unsrt style. PDF timestamps may vary. Check the distributed hashes before rebuilding.

For the optional reduced linear program, copy certificates/work to a scratch directory and run `python -B joint6.py && python -B extend6.py` there. Compare the two regenerated JSON files with the originals. The historical search logs in data are separate from these checks.

## Supplementary tests

The unified command also runs the tests below from the repository root. Assertions must be enabled. The first two need only the standard library. The third instruments the primary verifier in memory to check rational bounds on the weight correction.

~~~bash
python -IS verification/hostile.py .
python -IS verification/mutation.py .
(cd certificates/work/primal && python -B ../../../verification/outward.py)
~~~

The first test independently checks the seven primary supports and computes the determinants of their integer preconditioners modulo 65537. The second uses disposable copies and must reject all five mutations. The final test gives a relative correction strictly below 0.003481 for P13. These checks supplement the full-block tests. The 66 numbered displays in the paper are compiled directly from the TeX source. The guide in proofs/ maps the steps to their checks. The TeX and PDF govern equation references.
