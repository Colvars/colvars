# Colvars Dashboard 2 (cvdash) — collective variables in VMD

A VMD Tcl/Tk plugin to define, edit and inspect the collective variables
(colvars) and biases of VMD's Colvars module. You write or pick colvars; the
module computes them. The dashboard shows their values at the current frame,
over the whole trajectory in six linked plots, and on the structure in VMD's
3D window: atom groups, gradients, bias forces, rotations. Figures, sheets of
figures and movies of the plots following the trajectory come out of it ready
for a paper or a talk.

![The main window](docs/figures/window_timeline.png)

This is a from-scratch redesign of the Colvars Dashboard (`cv_dashboard`,
in `colvars/vmd/cv_dashboard` of the Colvars library, which is left
unchanged). It follows the design of the DihedralView and DynNetView
plugins: one Tcl package with a single command that scripts everything the
window does, a Tk-free core tested in text mode, a lazily loaded window with
the same look (toolbar, left panel, plot tabs, a Plot options panel, themes,
one text size), and tests that run inside VMD. See *Design* below.

**Tutorials:** [tutorials/](tutorials/README.md) has nine, on deca-alanine,
through every feature, each with its finished session, figures and tables
to open and explore; developers run them as tests of every feature.

## Install

The plugin is the `cvdash/` directory. Add this to `~/.vmdrc`:

```tcl
lappend auto_path /path/to/VMD-CVDash/cvdash
package require cvdash   ;# registers Extensions > Analysis > Colvars Dashboard 2
```

Then open **Extensions ▸ Analysis ▸ Colvars Dashboard 2**, or type `cvdash`
in the VMD console. It needs VMD 1.9.4 or later (Tcl/Tk 8.6) with its Colvars
module (the `cv` command). It is tested in VMD 2.0.0a6 (Colvars 2025-04-18)
and VMD 1.9.4a57 (Colvars 2022-04-14). Figures other than EPS need
Ghostscript; movies need ffmpeg.

It installs next to the original dashboard: the two do not share names
(`cvdash` and `::CVDash` here, `cv_dashboard` there). Use one at a time on a
given Colvars module.

**The compiled backend (optional).** Autocorrelations, correlations, the
lines of the plots of time, running means and the checks of numbers read
from sessions and colvars.traj files are computed in Tcl, or by a small C++
Tcl extension when one is built for the platform: the same numbers, much
faster (the autocorrelation time of 10,000 frames in about a millisecond
instead of 90). Build it once, with CMake and the Tcl
8.6 headers and stubs library (Homebrew's `tcl-tk@8`, or `tcl8.6-dev`):

```sh
cmake -S native -B native/build && cmake --build native/build
```

It writes `cvdash/native/cvdash_native-<os>-<machine>` (`.dylib`, `.so`,
`.dll`), one file for every VMD with Tcl 8.6 on that platform. The dashboard
loads it when it is there and gives the sums of the Tcl code on a test
series; `cvdash info` says whether it is used and, when not, why.
`CVDASH_NATIVE=0` turns it off. A VMD whose macOS code signature only admits
its own libraries (the VMD 1.9.4a57 app) cannot load it: the dashboard then
computes in Tcl.

## The window

A toolbar sits on top: sessions; the Colvars configuration (load, save, new
colvar, new bias, edit); export, figures and movies; *Compute* and *Cancel*
with a progress ring; the six plots; 3D focus and rendering; settings and
help. Below it, the left panel has three tabs:

- **Variables**: the molecule the module works on; the **colvar table**
  (each colvar in its colour, the components of vector colvars under it,
  imported series at the end) with the value at VMD's current frame and the
  mean and SD over the series; the **bias table** (type, energy at the
  current frame, colvars); the total bias energy and the RMS and largest
  atomic force. Double-click or Return edits, Delete deletes, Cmd/Ctrl+D
  duplicates, Cmd/Ctrl+C copies the configuration of the selection to the
  clipboard and Cmd/Ctrl+V pastes one; right-click for more (restrain here,
  focus in 3D, show atoms or gradient, print the statistics).
- **Setup**: the frames of the series (first, last, step), the time per
  frame (for axes in ps), *Compute when the configuration changes* and
  *Follow VMD's frame*; the unit system; load, save or edit the whole
  configuration; automatic colvars (protein and nucleic acids, VMD's labels);
  imported colvars.traj files.
- **3D view**: atoms, gradients, bias forces, rotations and volumetric maps
  of the selection (see *3D view*).

The plots fill the right side; a **Plot options** panel holds every setting
of the current plot. Both side panels can be hidden. *Settings* sets the text
size (8–24 pt), the window size, the theme (automatic, macOS native, flat,
VMD's own: the same themes as DihedralView and DynNetView) and the ffmpeg
program. The series are computed in the background, a few frames at a time:
the window and VMD stay usable, and *Cancel* keeps the previous series.

![The 2D plot and the Plot options](docs/figures/window_pair_options.png)

## Defining colvars: the editor

The editor shows the text of the selected colvars and biases **as written,
comments included** (the module returns its objects' configuration without
them), with syntax colouring, line numbers and brace matching. Its side panel
inserts, at the cursor:

- **Templates** of colvars, components, biases and other blocks (the
  `templates/*.colvars` files of the original dashboard, same format), with a
  filter and a preview;
- **Atoms** of a VMD selection, optionally *kept up to date* (a comment names
  the selection, and its atom numbers are written again when the
  configuration is applied or moved to another molecule); the atoms of a
  representation; VMD's labels (atoms, or a distance, angle or dihedral
  component per label); an `atomsFile` or `refPositionsFile`.

**Apply is all or nothing.** If the module refuses the text, its error is
shown under the text (with the line, when the error has one), and the
configuration is exactly as it was: the colvars, the biases acting on them,
their order and their names. Editing a colvar keeps the biases that act on
it. *Edit all* edits the whole configuration, top-level keywords included.

![The editor](docs/figures/editor.png)

Other ways to define colvars: **Colvars of the protein and nucleic acids**
(RMSD from frame 0, radius of gyration, orientation quaternion, rotation
angle and dipole, of the Cα atoms, or P and C4′, with the reference positions
written inline, so that no file is needed); **Colvars of VMD's labels** (a
distance, angle or dihedral per bond, angle or dihedral label); **Restrain
here** (a harmonic restraint centred on the selected colvars' current
values); loading a configuration file; pasting one. Colvars made from the
console with `cv config` are adopted too.

## Plots

Selecting colvars (or components, or imported columns) in the table shows
them in every plot and in 3D; with nothing selected the plots show every
colvar. The plots of time follow VMD's current frame; clicking a plot moves
VMD to a frame; on a plot, the arrow keys step through frames (Shift: 10,
Cmd/Ctrl: 50; Home, End).

| Tab | Shows |
|---|---|
| **Time series** | the selected colvars over frames or time, on one axis or one axis each (automatic: one each when their units differ), with a running mean; the centres of harmonic restraints (dashed) and the walls of harmonic walls (dotted, the far side shaded); periodic colvars without jumps across ±180°, or unwrapped. Scroll to zoom, drag to move, double-click for all frames |
| **Distribution** | histograms (probability density or frames per bin, bins automatic or fixed), or the free energy −kT ln P; the cumulative distribution, the mean, the restraints; the current value marked. Click: the frame with that value |
| **2D** | two colvars against each other: every frame as a point coloured by time, the density, or the free energy −kT ln P/Pmax with its scale; the path in time, the restraints, the correlation r; the current frame ringed. Click: the nearest frame |
| **Bias energy** | the energy of the selected biases (or all) and the total |
| **Forces** | the force the biases apply to the selected colvars, or the RMS and largest force on the atoms |
| **Correlation** | the correlation matrix of the colvars (Pearson; circular–circular or circular–linear for periodic ones); click a cell for the pair in the 2D plot. Or each series' autocorrelation, with its integrated correlation time τ (Sokal's window) and statistical inefficiency g |

Every colour scale can use any of 29 palettes (the series default to VMD's
colours, so that a colvar has the same colour in the tables, the plots and
the 3D view). Units follow the unit system: Å or nm, kcal/mol, kJ/mol, eV …

![Correlations of every colvar](docs/figures/window_corr_setup.png)

## 3D view

What the 3D view shows follows the selection of the tables, and the drawing
follows the trajectory:

- **Atoms**: the atom groups of the selected colvars as spheres, sticks,
  balls and sticks or points, a colour per group or the colvar's, restricted
  to a selection if you like;
- **Gradients**: an arrow on each atom of the selected colvars (or chosen
  components of vector colvars), the longest a given length or all scaled by
  a factor; *Move along it* shakes the atoms along the gradient;
- **Bias forces**: the forces each selected bias applies to the atoms (the
  other biases switched off for one update, then back on);
- **Rotations**: quaternion colvars as an axis with two "clock hands", at
  the atoms or the origin;
- **Volumetric maps**: isosurfaces of the maps of `mapTotal` colvars, with
  periodic images.

*Focus* centres and zooms the view on the selected colvars' atoms. The
dashboard deletes only its own graphics and representations.

![Atoms and gradients of two colvars](docs/figures/view3d.png)

## Scripting (works in text mode)

```tcl
package require cvdash
cvdash attach top                       ;# the module on a molecule (its config moves with it)
cvdash load run.colvars                 ;# or: cvdash config $text ?-replace {d1}?
cvdash auto protein                     ;# or: cvdash auto labels
cvdash restrain d1 ang -k 10            ;# harmonic, centred on the current values
cvdash -first 0 -last -1 -step 1 -dt 2.0
# -> molid 0 version 2025-04-18 units real colvars {d1 ang ...} biases {...} frames 1000 ...
cvdash columns                          ;# d1 ang dv[1] dv[2] dv[3] E:h1 E:total F:d1 atoms:rms ...
cvdash series d1                        ;# {frames} {values}
cvdash stats d1                         ;# n mean sd min max median tau g neff sem (circular for periodic)
cvdash value d1                         ;# at VMD's current frame
cvdash text d1                          ;# its text, as written; cvdash text: the whole configuration
cvdash units gromacs                    ;# the configuration read again in other units
cvdash traj save run.colvars.traj       ;# cvdash traj load a.traj b.traj ?-stride n -skip k?
cvdash view targets {d1 ang} {h1}; cvdash view atoms on; cvdash view grads on
cvdash focus d1
cvdash export results -prefix run1      ;# config, series, stats, histograms, colvars.traj, metadata
cvdash session save my.cvdash           ;# cvdash session load my.cvdash
cvdash figures figs -plots {timeline dist pair} -formats {pdf png} -3d 1 -letters 1 -sheet 1
cvdash movie cv.mp4 -plots {timeline pair} -3d 1 -step 5
```

Every command checks its arguments before anything changes and names what
is wrong; a failed change leaves the configuration and the series as they
were. If the window is open, it shows the changes.

## Sessions, export, figures and movies

- **Sessions** (`.cvdash`): the configuration (as written), the series, the
  imported series, the 3D settings and the window (plot settings, selection,
  view). They reopen on the same molecule, one with the same atoms, or the
  molecule's files loaded again. A session records the folder it was saved
  in: moved or copied together with its files (a project folder, the
  tutorials), it finds them again at the same place relative to it, the
  molecule's files and those the configuration names. Session files are data: they are read and
  checked, never evaluated; a configuration that makes the module run Tcl
  code (`sourceTclFile`, scripted colvars) is refused unless trusted.
- **Export**: the configuration (`.colvars`), the series and the statistics
  of every column (CSV, with the autocorrelation time, the statistical
  inefficiency and the effective sample size), histograms, a colvars.traj
  file of the analysed frames (the module's own format) and a metadata file.
  Every file is written under a temporary name and renamed when complete.
  From the window, export runs in the background with a progress bar and
  *Cancel*; a change of the configuration or of the series stops it, and a
  file half written is removed.
- **Figures**: the plots as PDF, PNG, TIFF or EPS at any size and text
  scale, with panel letters, and the 3D view rendered by VMD (snapshot,
  internal Tachyon, or the external Tachyon at the figure's resolution); *Also
  one sheet* assembles every panel into one PNG.
- **Movies**: the chosen plots and the 3D view following the trajectory, as
  MP4, WebM or PNG frames, with a caption giving the frame and its time.

## Design

The Colvars Dashboard follows the principles of DihedralView and DynNetView:

- **One package, one command.** `cvdash` opens the window, and its options
  and subcommands do everything the window does.
- **Science without Tk.** `config.tcl`, `core.tcl`, `stats.tcl`,
  `traj.tcl`, `viz3d.tcl`, `export.tcl`, `session.tcl` and `prefs.tcl` never
  use Tk; the window's modules are loaded only when it opens. Everything but
  the window is tested in `vmd -dispdev text`, the 3D overlay included.
- **Changed whole, or not at all.** A change of the configuration (an edit,
  a file, a paste, a change of units, another molecule, a session) is
  applied completely, or the module is built again as it was and the
  module's error is raised. If part of the previous configuration cannot be
  built again (a file that has gone), that part is never dropped: it stays in
  the configuration, shown greyed as *not built* with the module's reason,
  and is tried again after every later change. The series are computed by a
  job and published whole when it ends; a cancelled or failed job, or one
  made obsolete by a change of the configuration, leaves the previous series.
  Nothing of the configuration or the series changes while a movie is made.
- **Never trust what is read.** Sessions, preferences and colvars.traj files
  are parsed as data and every value is checked; nothing is evaluated. A
  session may not expand beyond 400 MB when decompressed. Values that are
  not numbers (a colvar the module cannot compute, `nan` in a colvars.traj
  file) are kept as missing values: statistics, correlations and plots leave
  them out, instead of failing or counting them as 0.
- **VMD state is borrowed, not taken.** Every `atomselect` is deleted, also
  on errors; the dashboard deletes only its own graphics and
  representations; the view of every molecule is kept when the module reads
  its configuration again; the biases' `apply_force` is restored after the
  forces of one bias are drawn; atom coordinates are restored after *Move
  along the gradient*.
- **Responsive.** The series are computed, and export runs, about 50 ms at
  a time; the tables and plot markers that follow the trajectory are
  refreshed at most every 120 ms. The autocorrelation behind τ is computed,
  in Tcl, by direct sums for its first lags and by an FFT for long windows
  (the same sums to rounding: 10,000 frames of a slowly decorrelating series
  in 0.1 s instead of 0.8 s), or by the compiled backend (1 ms); its sums
  are kept with the series, so the table, the autocorrelation plot and
  export compute them once.
  Hovering over the 2D plot looks only at the points near the pointer.

And, as in the original dashboard, **the module interprets the
configuration, the dashboard does not.** It only splits the text into its
top-level pieces (keywords, and the blocks of colvars and biases), so that
each object keeps the text it was written with and can be edited, replaced or
removed on its own. Choices specific to Colvars:

- **The dashboard keeps the text.** Each colvar and bias keeps its block as
  written, comments and all; the whole configuration is the top-level lines
  followed by the blocks. What the console changes with `cv` is adopted
  (objects made there get the module's text, those deleted there are
  dropped).
- **Rebuilding is how a change is undone.** Replacing a colvar rebuilds the
  module from the text (`cv reset`, then the whole configuration), so that
  the biases acting on it are made again. Adding objects without replacing
  any is applied incrementally, and keeps the state of existing biases.
- **Stable names.** Unnamed biases get the name the module would give them
  (`harmonic1` …) written into their text, so that a rebuild never renames
  a bias.
- **Numbers the module can read.** Atom numbers are VMD atom indices + 1, as
  the module's VMD interface reads them (not PDB serial numbers). Automatic
  colvars write their reference positions inline.
- **File names that stay valid.** The module reads relative file names
  (`refPositionsFile ref.pdb`) from VMD's working folder, and the dashboard
  builds the configuration again later, from wherever VMD is then. So a
  relative name of an existing file is written as an absolute one when the
  configuration is applied (a loaded file: relative to its folder; the editor
  and the console: to the working folder).
- **Imported series are data, not colvars.** A colvars.traj file becomes
  columns matched to the frames (the old dashboard made scripted colvars of
  them): they are plotted, compared and exported with the colvars, but have
  no atoms or gradients and take no biases.

### From the original dashboard

| Colvars Dashboard (`cv_dashboard`) | Colvars Dashboard 2 (`cvdash`) |
|---|---|
| Table of colvars with values | Colvar table with current value, mean and SD; components; imported columns; colours shared with plots and 3D |
| Biases tab with energies | Bias table with type, energy and colvars; total energy and atomic forces |
| Editor with templates and helpers | Editor with the same templates, syntax colouring, line numbers, brace matching, filtered templates with preview, error shown inline; all-or-nothing apply that keeps dependent biases |
| Magic comment `# auto-updating selection` | Kept (the same comment), inserted by *Keep up to date* |
| Timeline, pairwise and histogram windows (multiplot) | Six plots in tabs: time series with restraints, distribution/PMF, 2D (points, density, free energy), bias energy, forces, correlation and autocorrelation |
| Show atoms, gradients, forces, rotation, volmaps (buttons) | The same, following the table's selection and the trajectory; focus; scaling of arrows; animate the gradient |
| Protein/NA auto-colvars (reference file written to disk) | The same colvars, reference positions inline |
| Colvars from labels | The same, plus insertion of labels into the editor |
| Colvars from traj files (scripted colvars) | Imported series (data) matched to frames, with a stride given or found |
| Save traj file | colvars.traj export (all or analysed frames), plus CSV of series, statistics, histograms |
| Units menu | Units, the configuration rebuilt in the new units (a change of units with live colvars corrupts their values otherwise) |
| — | Sessions, figures and figure sheets, movies, scripting of everything, themes and text size, keyboard frame stepping |

## Layout

```
cvdash/
  pkgIndex.tcl, cvdash.tcl   package, menu entry, the scripting command
  lib/config.tcl     configuration text: blocks, names, auto-updating selections, templates, automatic colvars
  lib/core.tcl       the module: attach, apply (all or nothing), sync with the console, units; values; the series job
  lib/stats.tcl      statistics: circular ones, histograms, free energies, correlations, autocorrelation and τ
  lib/traj.tcl       colvars.traj files: reading (restarts, vectors, frame matching) and writing
  lib/viz3d.tcl      atoms, gradients, bias forces, rotations and volumetric maps in the 3D window
  lib/export.tcl     exported files          lib/session.tcl    session files      lib/prefs.tcl   preferences
  lib/fonts.tcl, theme.tcl, tooltip.tcl, icons.tcl, colormaps.tcl, plotlib.tcl   (shared with DynNetView)
  lib/plots.tcl      the six plots
  lib/editor.tcl     the configuration editor
  lib/figures.tcl    figure export          lib/movie.tcl      movies
  lib/gui.tcl        main window: menus, toolbar, Variables/Setup/3D tabs, plots, computing the series
  lib/gui_io.tcl     sessions, configuration files, export, figure and movie dialogs
  lib/gui_opts.tcl   the Plot options panel; showing and hiding the side panels
  templates/         colvar, component, bias and other templates (from cv_dashboard)
  icons/             icon PNGs; make_icons.py draws them
  native/            the compiled backend, when built (cvdash_native-<os>-<machine>.<ext>)
native/
  cvdash_native.cpp  the optional compiled backend (a Tcl stubs extension): autocovariances by FFT, dot products,
                     plot lines, running means, checks of numbers
  CMakeLists.txt     its build
tests/
  common.tcl         shared: paths, the test system, check
  test_core.tcl      text mode: configuration and rollback, the series against VMD's measure commands, statistics, colvars.traj, automatic colvars, 3D, export
  test_session.tcl   text mode: sessions, other molecules, sessions moved with their files, corrupt and hostile files, preferences
  test_hardening.tcl text mode: arguments, molecules without frames or deleted, names, unnamed biases, legacy walls, relative paths,
                     blocks that cannot be rebuilt, missing values, traj restarts, decompression bombs, movies in progress
  test_fast.tcl      text mode: the fast paths give what the plain ones did: autocorrelation by FFT and by the compiled
                     backend, τ, the correlation matrix, the running mean, checks of numbers, keywords, colvars.traj
                     reading (the same errors), export in steps (cancelled, stopped by a change), the colvars.traj
                     writer, 3D arrows (the same, nothing left behind)
  test_gui.tcl       windowed: every plot and option, hover, click, zoom, 3D, the editor, table actions, units, sessions, export, figures, a movie, appearance
  prof.tcl           a profiler of the plugin's procedures (calls, self and inclusive time; with
                     CVDASH_PROF_WALL=1 the scripts report wall-clock times only)
  profile_core.tcl   text mode: where the time goes, on a large system (CVDASH_PROF_PSF, _DCD, _COPIES)
  profile_gui.tcl    windowed: drawing, hovering, following the trajectory, the editor, 3D, figures (run it sourced: see its header)
docs/figures/        screenshots of the window
tutorials/           nine tutorials on deca-alanine: README, run.tcl (the tutorial as a script, with checks),
                     output/ (its finished session, figures, tables), images/; data/ (the trajectories, made with NAMD)
```

Run the tests from `VMD-CVDash/`:

```sh
vmd -dispdev text -e tests/test_core.tcl < /dev/null | grep -E "FAIL|RESULT"
vmd -dispdev text -e tests/test_session.tcl < /dev/null | grep -E "FAIL|RESULT"
vmd -dispdev text -e tests/test_hardening.tcl < /dev/null | grep -E "FAIL|RESULT"
vmd -dispdev text -e tests/test_fast.tcl < /dev/null | grep -E "FAIL|RESULT"
CVDASH_OUT=/tmp/cvd vmd -dispdev win -e tests/test_gui.tcl < /dev/null; grep -E "FAIL|RESULT" /tmp/cvd/gui.log
```

They use the RMSX test system under `~/work/VMD_tests` (or
`CVDASH_TEST_PSF` / `CVDASH_TEST_DCD`). Current results: 90, 30, 62, 52 and
111 checks, all passing in VMD 2.0.0a6 (Colvars 2025-04-18) with the compiled
backend, and without it (`CVDASH_NATIVE=0`: 45 and 110), and in
VMD 1.9.4a57 (Colvars 2022-04-14), which computes in Tcl. Series of 1,000 frames of 9 colvars (28 columns, an RMSD over
353 Cα and a dipole over the whole protein among them) take 0.17 s.

## Notes and limits

- Rebuilding the module (editing a colvar, changing units, another molecule)
  starts every bias afresh: the state of history-dependent biases
  (metadynamics hills, ABF samples) loaded into the module is lost. Adding
  colvars and biases does not rebuild.
- Computing the series calls `cv update` at each frame, as the original
  dashboard did; a history-dependent bias accumulates as it would in a
  simulation.
- Scripted colvars need their Tcl procedures defined before the
  configuration is applied.
- The snapshot renderer of some VMD 2 builds renders black in scripts; the
  internal Tachyon renderer works everywhere.
- Correlations of the components of a unit quaternion are those of numbers,
  not of rotations.
- Unlike the original dashboard, the plugin binds no keys in VMD's 3D
  window: the frame keys work on the plots.

Please cite the Colvars Dashboard and the Colvars library when you use them:
J. Hénin, L. J. S. Lopes, G. Fiorin, *J. Chem. Theory Comput.* **18**, 1945
(2022), https://doi.org/10.1021/acs.jctc.1c01081; G. Fiorin, M. L. Klein,
J. Hénin, *Mol. Phys.* **111**, 3345 (2013),
https://doi.org/10.1080/00268976.2013.813594.
