# Rerun record, 2026-12-02: comment and docstring edits

Version 1.2.1 edited comments and docstrings in `clock_ineq.py`, `finiteness_check.py`, `trunc_vacuum_certify.py`, `clock_core.py`, `weak_value_clock.py` and `run_table.sh` (plus `out/README.md`). `trunc_vacuum_scan.py` is unchanged from version 1.2.0.

The code is unchanged apart from comments and docstrings. This was checked by parsing old and new files into syntax trees, removing every docstring, and comparing the trees (for the shell script, the text with comment lines removed). All files are identical.

Reruns were done on a Linux server, 4 threads, low priority.

## finiteness_check.py

The output equals `finiteness_check.out`, except for the archived file's first two lines, a runtime warning copied in by hand from standard error.

## trunc_vacuum_certify.py 0.1 1 300 34 1

The CERT line and every certified number are identical, including NEGATIVE=True, UB 0.93367967, F(ell) >= 7.391453 and slack <= -6.4577733.

Archived in versions 1.2.0 and 1.2.1:

    step B: ell_hat top eigenvalue 17.0904, residual 6.896e-63 defect 6.955e-65 eta2=3.352e-62
    t=697s
    CERT K=300 eps=0.1 kappa=1: vac tau <= 0.93367967 ; vac F(ell) >= 7.391453 ; slack <= -6.4577733 ; NEGATIVE=True

Rerun:

    step B: ell_hat top eigenvalue 17.0904, residual 6.900e-63 defect 7.036e-65 eta2=3.383e-62
    t=1489s
    CERT K=300 eps=0.1 kappa=1: vac tau <= 0.93367967 ; vac F(ell) >= 7.391453 ; slack <= -6.4577733 ; NEGATIVE=True

The step B diagnostic differs only in the residual (6.896e-63 vs 6.900e-63), defect (6.955e-65 vs 7.036e-65) and eta2 (3.352e-62 vs 3.383e-62). The code is identical, so the difference comes from the run and not from the edits. The CERT line, which carries every certified number, is identical in both runs, so these changes reach no certified digit. The timing line differs too (697 s vs 1489 s at low priority).

## Not rerun

For version 1.2.1 the K = 400 run and the table runs were not rerun (documented times 2670 s and up to 5400 s). Their scripts' code is identical by the same check.

## Version 1.2.2

This record describes the reruns made for version 1.2.1. File names are those of version 1.2.2. For version 1.2.2 the weak-value outputs and the K = 300 and K = 400 certificates were run again, and `out_trunc_vacuum/certificates.txt` now holds those runs. Its CERT lines are unchanged, and every margin of the weak-value outputs is the same to the digits printed, apart from the double-precision comparison line of the 40-digit confirmation, which differs from the thirteenth significant digit on. Its K = 300 step B line equals the "Rerun" line above, not the "Archived" line, and its times are 2426 s (K = 300) and 9367 s (K = 400).
