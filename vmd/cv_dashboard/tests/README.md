# Colvars Dashboard tests

They are not installed with the plugin. Run them from `vmd/cv_dashboard/`. Failed checks start with
`FAIL`, and each script ends with a line `RESULT checks=N fails=M`.

## Dashboard

These need a protein of 200 to 400 residues with charges (numbered from any residue), and a trajectory of at least 100 frames:
```
export CVDASH_TEST_PSF=protein.psf CVDASH_TEST_DCD=protein.dcd
for t in config core session hardening fast; do
  vmd -dispdev text -e tests/test_$t.tcl < /dev/null | grep -E "FAIL|RESULT"
done
CVDASH_OUT=/tmp/cvdash vmd -e tests/test_gui.tcl < /dev/null; grep -E "FAIL|RESULT" /tmp/cvdash/gui.log
```
`test_gui.tcl` needs a display (e.g. `xvfb-run`), of 1500 × 900 or more to run every check. Do not give it the option `-dispdev`: VMD's launch
script then unsets `DISPLAY`. Output files go to `CVDASH_OUT` (default `tests/out`).

- `test_config.tcl`: special comments, long atom lists, reference positions, temperature, test loads
- `test_core.tcl`: configuration and rollback, series, statistics, colvars.traj files, 3D, export
- `test_session.tcl`: sessions, also moved, corrupt or hostile; preferences
- `test_hardening.tcl`: unusual or invalid input
- `test_fast.tcl`: optimized code gives the same results as plain code; more checks with the
  compiled backend
- `test_gui.tcl`: the window
- `profile_core.tcl`, `profile_gui.tcl`, `profile_scaling.tcl`, `prof.tcl`: profiling

## AI assistant

See `assistant/README.md`.
