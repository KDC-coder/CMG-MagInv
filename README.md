# CMG-MagInv

Fortran software for three-dimensional magnetic inversion on nested cubic
grids. This repository accompanies *Cascadic Multigrid Magnetic Inversion
with L₁ and Total Variation Regularization* by Decheng Kong, Ruiting Li,
Kejia Pan and Nuozhe Zhang, Central South University.

**Start with the [synthetic example](#run-the-synthetic-example)** to test
the solver. To inspect the paper without running an inversion, open the
[reference tables](03_Results/) or [redraw all 14 figures](#redraw-the-paper-figures)
in MATLAB. Only the field calculation needs a local copy of the
[terrain data](#prepare-the-field-terrain).

| Directory | Contents |
| --- | --- |
| [01_Fortran](01_Fortran/) | Inversion, parameter screening, terrain conversion and launch scripts |
| [02_Data](02_Data/) | Survey grids, observations, selected parameters and synthetic bodies |
| [03_Results](03_Results/) | Numerical tables, figure data and three-dimensional models for the paper |
| [04_Visualization](04_Visualization/) | MATLAB functions to draw figures and prepare plot data from new runs |

[Installation](#installation-and-requirements) · [Run options](#run-options) ·
[Screening](#parameter-screening) · [Field terrain](#prepare-the-field-terrain) ·
[File formats](#read-the-inputs-and-outputs) · [Slurm](#repeat-the-hpc-timings) ·
[Data and reuse](#data-sources-and-reuse) · [Support](#license-citation-and-support)

## Installation and requirements

Clone the repository or extract a source release into a writable folder.
Keep the directory structure intact. Use the commands below from the
repository root unless a step specifies another directory.

| Task | Software |
| --- | --- |
| Inversion and screening on Windows | Open an Intel oneAPI x64 command prompt with Visual Studio C++ build tools, Intel Fortran and oneMKL. The launcher uses Windows PowerShell for verification. |
| Inversion and screening on Linux | Install GNU Fortran with OpenMP, BLAS, LAPACK, GNU Make, awk and GNU coreutils. Intel `ifx` or `ifort` with oneMKL is also supported. |
| Repeated timings | Linux with Bash and Slurm, plus the compiler and libraries above |
| Figure reproduction | MATLAB R2025a Update 1, with base MATLAB functions |
| Field terrain preparation | GDAL with the HFA and XYZ drivers, available with QGIS, and a Fortran compiler |

The local test environment used 64-bit Windows, Visual Studio 2022,
Intel Fortran `ifx` 2025.3 and oneMKL 2025.3. The solver uses OpenMP and
double precision BLAS and LAPACK. MATLAB runs independently of the
Fortran compiler. For three grids, use the [HPC allocation](#repeat-the-hpc-timings)
as a memory planning reference. A first grid run uses much less memory.

On Debian or Ubuntu, the GNU build dependencies can be installed with

```sh
sudo apt install gfortran make libblas-dev liblapack-dev gawk coreutils
```

## Run the synthetic example

The launchers verify the source and input files, compile the required
program in a new output directory and run it. This example inverts
1,681 observations of four uniformly magnetized cubes on the coarsest
grid. Start in the repository root.

**Windows command prompt**

```bat
cd 01_Fortran
run.bat synthetic
```

**Linux shell**

```sh
cd 01_Fortran
sh run.sh synthetic
```

Check `../03_Results/Runs/synthetic-C-M1/level_statistics.csv`. The reference
run has 19,652 active cells, 160 ADMM iterations, a final weighted root
mean square misfit (WRMS) near 0.999574 and status `converged`. Small
differences in solver iteration counts can result from floating point
reductions in different BLAS implementations.

### Run options

Run the following commands from `01_Fortran`. Windows PowerShell users
can prefix `run.bat` with `.\`.

| Calculation | Windows command prompt | Linux shell |
| --- | --- | --- |
| Screen parameters on M1 | `run.bat synthetic screen` | `sh run.sh synthetic screen` |
| A, start each grid independently | `run.bat synthetic A 3` | `sh run.sh synthetic A 3` |
| B, prolong the model at both transfers | `run.bat synthetic B 3` | `sh run.sh synthetic B 3` |
| C, prolong the model, slack variable and multiplier | `run.bat synthetic C 3` | `sh run.sh synthetic C 3` |
| Reset the auxiliary variables only at the last transfer | `run.bat synthetic reset 3` | `sh run.sh synthetic reset 3` |
| Field inversion after terrain preparation | `run.bat field C 3` | `sh run.sh field C 3` |

Argument order is `survey method levels output_directory`. Choose `synthetic`
or `field`, then `A`, `B`, `C`, `reset` or `screen`. The default is C on one
grid. A, B and C accept 1, 2 or 3 grids. The reset control uses three
grids and screening uses one. Case C and the reset control start M3
with the same magnetization. Their auxiliary variables differ.

By default, results go to `03_Results/Runs/<survey>-<method>-M<levels>/`.
The launcher refuses to overwrite an existing directory. To repeat the
first run with four threads, choose a fresh directory relative to `01_Fortran`.

```sh
CMG_THREADS=4 sh run.sh synthetic C 1 ../03_Results/Runs/test-four
```

In a Windows command prompt use `set CMG_THREADS=4` followed by
`run.bat synthetic C 1 ..\03_Results\Runs\test-four`. The default is
eight threads. Set `FC` to select a compiler, for example `FC=gfortran`
in the Linux environment or `set FC=ifx` in a Windows command prompt.

### Parameter screening

Screening tests three pairs for the synthetic model and six for the
field survey. For the field survey, use `run.bat field screen` or
`sh run.sh field screen` after preparing the terrain. Block 0 in
[split.csv](02_Data/Field/split.csv) contains 1,287 training stations.
Blocks 1 to 9 each contain 16 validation stations. The final inversion
uses all 1,431 stations.

Read `trials.csv` and `selected_parameters.txt` in the screening output.
The paper's screening used local GPU matrix products. The distributed
Fortran program evaluates the same trials with CPU BLAS. On the tested
Windows system, all nine trials gave the same selection decisions and
ADMM counts. CGNR totals differed by up to 34 steps. The largest absolute
difference in the imbalance score was below 0.000036.
The inversion launchers use the supplied `parameters.txt` even after
a new screening run.

| Survey | Fixed TV coefficient β | λ times M1 cell volume | ρ times M1 cell volume |
| --- | ---: | ---: | ---: |
| Synthetic | 30 m | 6.075 | 100 |
| Field | 500 m | 2.5 | 150 |

The grid spacing halves at each refinement. The three directional
differences use β divided by the grid spacing. The weight β stays
fixed within each survey.

## Prepare the field terrain

1. Obtain **ASTER GDEM V1**, the 30 m IMG product, from
   [Geospatial Data Cloud](https://www.gscloud.cn/sources/details/310?pid=302).
   Select tile `N39E141` in Japan. Extract `ASTGTM_N39E141.img.zip` into
   a private folder named `terrain` beside the repository. The raster is
   `ASTGTM_N39E141O.img`, ending in the letter O.
2. Open a shell with `gdal_translate` on the path, such as the OSGeo4W
   shell supplied with QGIS. From `01_Fortran`, export the original pixels
   without resampling.

```sh
gdal_translate -srcwin 1600 407 435 869 -b 1 -of XYZ -co ADD_HEADER_LINE=YES -co COLUMN_SEPARATOR=COMMA "../../terrain/ASTGTM_N39E141O.img" "../../terrain/terrain.csv"
```

3. From `01_Fortran`, convert the exported points into the three solver
   matrices. The converter requires a fresh destination for these files.

**Windows with Intel Fortran**

```bat
ifx /nologo /O2 xyz_to_dem.f90 /exe:xyz_to_dem.exe
xyz_to_dem.exe "..\..\terrain\terrain.csv" "..\02_Data\Field"
run.bat field C 1
```

**Linux with GNU Fortran**

```sh
gfortran -O2 xyz_to_dem.f90 -o xyz_to_dem
./xyz_to_dem "../../terrain/terrain.csv" "../02_Data/Field"
sha256sum -c inputs.sha256
sh run.sh field C 1
```

The three matrices `Xdem.csv`, `Ydem.csv` and `Zdem.csv` have 869 rows
from south to north and 435 columns from west to east, at 30 m intervals
in WGS 84 / UTM zone 54N (EPSG:32654). Both launchers check their
SHA-256 digests against [inputs.sha256](01_Fortran/inputs.sha256).
If verification fails, check the tile version and projection. The
reference IMG digest is
`e32dac3234316a125f77a976d1dc6bc689266573153d76fe674de8c28b209165`.
The field M1 reference has 16,691 active cells, 127 ADMM iterations
and a final WRMS near 0.976685.

## Read the inputs and outputs

[02_Data/Synthetic](02_Data/Synthetic/) and [02_Data/Field](02_Data/Field/)
contain `grid.txt` (M1 dimensions, limits, field direction, model bounds,
initial value, iteration limits and CGNR tolerance), `parameters.txt`
(unscaled λ and ρ) and `observations.txt`. The synthetic `bodies.txt`
gives lower and upper limits along each axis and magnetization in A/m.
The synthetic noise has a standard deviation of 2% of the root mean
square of the exact anomaly. The supplied observations preserve the
noise realization used in the paper.

| Observation column | Synthetic | Field |
| --- | --- | --- |
| 1, 2 | North and east (m) | Easting and northing (m) |
| 3 | Depth −50 m | Depth −1,500 m |
| 4 | Exact anomaly (T) | Processed anomaly (T) |
| 5 | Inverse standard deviation (1/T) | Inverse standard deviation (1/T) |
| 6 | Noisy anomaly (T) | Repeated processed anomaly (T) |

Depth increases downwards. The solver fits synthetic column 6 and
field column 4. It tapers the field weights near the survey boundary.
Multiply anomalies by 10⁹ to convert tesla to nT.

| File in a run directory | Contents |
| --- | --- |
| `solver.log` | Progress and error messages |
| `level_statistics.csv` | Active cells, misfit, iteration counts, residual ratios, status and seconds per grid |
| `iteration_history.csv` | Each ADMM step, CGNR target, achieved residual and inner iteration count |
| `tv_scaling.csv` | Cell widths, TV coefficient and directional scale factors |
| `Inverse_solution_magnetic.txt` | Three cell centre coordinates in metres, magnetization in A/m, rock fraction and cell index starting at 1 |
| `survey.txt` | Coordinates, observed and predicted anomalies, observed minus predicted anomaly, effective standard deviation and input column 4, with magnetic quantities in T |
| `synthetic_metrics.csv` and `synthetic_iou.csv` | Model errors, volumes and overlap at different thresholds |

M1 files have no suffix. M2 and M3 files use `_l2` and `_l3`. The suffix
`_I` identifies a starting model. For example, compare
`Inverse_solution_magnetic_l3_I.txt` and `Inverse_solution_magnetic_l3.txt`.
The `cgls_*` output columns refer to CGNR. Check for `converged` and
`cgls_capped_above_tol` equal to zero on each requested grid. ADMM
requires both residual ratios to be at most one and the target and
achieved CGNR relative residuals to be at most 0.0001. WRMS monitors
the data fit and does not terminate the inversion.

## Redraw the paper figures

Set the MATLAB current folder to the repository root and run

```matlab
addpath('04_Visualization')
plot_all
```

This writes `Figure_01.pdf` through `Figure_14.pdf` under
`03_Results/Plots/`. Run `Figure_04` to redraw one figure or
`Figure_04([], 'my_plots')` to choose a different destination.
Repeating an export replaces the corresponding PDF. The MATLAB plots
use the paper's numerical values. Font metrics and rendering may differ
from the typeset figures.

| Paper item | Reference files in [Synthetic](03_Results/Synthetic/) or [Field](03_Results/Field/) |
| --- | --- |
| Figure 1 | Grid transfer diagram drawn in [Figure_01.m](04_Visualization/Figure_01.m) |
| Figures 2 and 9 | `Figure2.csv`, `Figure2-bodies.txt` and `Figure9.csv` |
| Figures 3 and 10 | `Figure3.csv` and `Figure10.csv`, all screening trials |
| Figures 4 and 11 | `synthetic.mat` and `field.mat`, magnetization and section coordinates |
| Figures 5 and 12 | `Figure5.csv` and `Figure12.csv`, convergence histories |
| Figures 6 and 13 | `Figure6.csv`, `Figure13.csv` and `Figure13f.csv`, predictions and residuals |
| Figures 7 and 8 | `Figure7.csv`, `Figure8a.csv` and `Figure8bc.csv`, transfer control and model recovery |
| Figure 14 | `field.mat` and `Figure14.csv`, profiles interpolated to 555 km easting |
| Tables 1–3 and 4–6 | `Table1.csv` through `Table6.csv`, including all three paired timings |

The MAT files hold coordinate vectors in metres and magnetization in
A/m indexed by `(z,x,y)`. Inactive cells have value `NaN`. For example,
`fq3` is field model C on M3, `fa3` is model A and `f3x`, `f3y`, `f3z`
are their axes. Synthetic variables start with `s`. Table 5 uses the
nearest grid column. Figure 14 interpolates between adjacent active
columns before computing half peak depths.

## Repeat the HPC timings

The paper used one Slurm array task per survey. Each task requested
one node, one process, eight CPU threads, 64 GiB of memory and a
48 hour time limit. The recorded processor was an Intel Xeon Gold
6248R at 3.00 GHz. The runs used Intel Fortran Classic (`ifort`)
with `-O3 -fp-model precise -qopenmp -heap-arrays -mkl`.
OpenMP and MKL dynamic thread adjustment were disabled. The OpenMP
stack size was 128 MB per thread.

From `01_Fortran` on a login node, load the compiler and numerical
libraries for your site. Configure the Slurm account, partition and
quality of service if required. Preview the job before submitting.

```sh
sh work.sh plan synthetic
sh work.sh synthetic
```

The first command prints the plan. The second submits a job. Replace
`synthetic` with `field` or `both` after preparing the terrain. With no
argument, `sh work.sh` selects the synthetic survey when all terrain
matrices are absent and both surveys when all three match.

Each task runs ABC, BCA and CAB sequentially on its node, followed
by the untimed reset control. The paper reports A, B and C for the
synthetic example and A and C for the field example. A uses M3
`level_wall_s`. B and C use M3 `cumulative_wall_s`, including coarser
grids and both transfers. The speedup is the median of the three
within-round ratios of A time to the comparison time. The reference
medians for C are 2.30 for the synthetic survey and 3.67 for the field
survey. Wall times depend on the machine and its workload.

Look under `03_Results/Runs/<job>/<survey>/` for `progress.csv`,
`Table3.csv` or `Table6.csv`, and `DONE`. If `REVIEW` appears, inspect
convergence and transfer checks before using the results.

### Plot a completed job

Copy the job directory to the same relative path on a computer with
MATLAB. From the repository root, replace `123456` with the array job ID.

```matlab
addpath('04_Visualization')
job = fullfile('03_Results','Runs','123456');
collect_run(job)
data = fullfile(job,'PlotData');
plot_all(data)
```

Use `plot_all(data)` for a job with both surveys. For a single survey,
call the relevant function, for example `Figure_04(data)` or
`Figure_11(data)`. The collector uses round one for model and convergence
plots, all three rounds for timings and the final control for Figure 7.
The survey and screening panels use the fixed benchmark inputs.
To display a new screening run, copy its `trials.csv` to the new
`PlotData/Synthetic/Figure3.csv` or `PlotData/Field/Figure10.csv`.
Keep the distributed reference directories unchanged.

## Data sources and reuse

The synthetic model and its noisy observations are supplied for direct
testing. The field data are derived from T. Nakatsuka and S. Okuma
(2009), [GSJ Open-File Report 516](https://www.gsj.jp/data/openfile/no0516/english.html),
mesh 5941, Geological Survey of Japan, AIST. The authors interpolated
the survey onto a 500 m grid, removed the terrain response, continued
the anomaly to 1,500 m above sea level, and applied a taper and a
Gaussian low pass filter. Credit the source and describe these changes
when reusing the processed data. See the [GSJ terms](https://www.gsj.jp/en/license/index.html).

The ASTER GDEM V1 data set is provided by the
[Geospatial Data Cloud](https://www.gscloud.cn/) site, Computer Network
Information Center, Chinese Academy of Sciences.
[The provider's terms](https://www.gscloud.cn/help/detail/uses/160)
restrict redistribution. Obtain your own copy. Keep the download,
raster, point export and three DEM matrices private unless you have
permission to redistribute them. The reference plots are available
from the packaged model and station data without access to the DEM.

### Optional check of the magnetic observations

After preparing the terrain, obtain `5941.mgc` from the
[GSJ grid archive](https://www.gsj.jp/data/openfile/no0516/allmgc.tgz)
and place it in the private `terrain` directory. The file has SHA-256
`fd2c323afb6606c65b9448434d644e5fc5281fc731aa6f1c166d9b35412572d2`.
The supplied `projection.mat` stores the projected coordinates of the
regional grid in kilometres. In MATLAB, start at the repository root.

```matlab
addpath('04_Visualization')
prepare_figure9(fullfile('..','terrain','5941.mgc'))
```

This reconstructs the two anomaly maps, compares them with Figure 9
and writes the rebuilt observations, plot data and PDF under
`03_Results/Runs/rebuilt-field/`. The check allows an absolute
difference below 10⁻⁷ nT. The supplied solver inputs stay unchanged.

## Troubleshooting

| Symptom | Action |
| --- | --- |
| Compiler unavailable or unresolved BLAS symbols | Load the compiler and matching libraries in the same shell. Check `FC`. |
| Checksum mismatch | Use an unmodified checkout. Preserve file line endings and verify the original terrain version. |
| Output already exists | Give the launcher a new fourth argument or the MATLAB collector a new second argument. |
| Memory allocation fails | Test M1 first. Move the three grid inversion to a node with sufficient memory. |
| MATLAB cannot find a function | Start from the repository root and run `addpath('04_Visualization')`. |

## License, citation and support

The [MIT license](LICENSE) covers the original code and documentation.
Survey data and third-party materials retain their respective terms.
Use [CITATION.cff](CITATION.cff) to cite the software. Include the release
or commit identifier you used when reporting results.

For technical questions contact [Decheng Kong](mailto:kongdc@csu.edu.cn).
Include the operating system, compiler, command and relevant log output.
