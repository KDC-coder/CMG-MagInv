@echo off
setlocal EnableExtensions DisableDelayedExpansion
rem Native Windows driver for the paper inputs. Run in a Fortran compiler prompt.
set "survey=%~1"
set "method=%~2"
set "levels=%~3"
set "out=%~4"
if not "%~5"=="" goto usage
if "%survey%"=="--help" goto help
if "%survey%"=="/?" goto help
if not defined method set "method=C"
if "%method%"=="reset" if not defined levels set "levels=3"
if not defined levels set "levels=1"
if not defined CMG_THREADS set "CMG_THREADS=8"
if not "%levels%"=="1" if not "%levels%"=="2" if not "%levels%"=="3" goto usage
set "prefix="
if "%survey%"=="synthetic" (
    set "input=..\02_Data\Synthetic"
    set "beta=30"
) else if "%survey%"=="field" (
    set "input=..\02_Data\Field"
    set "beta=500"
    set "prefix=field-"
) else goto usage
set "mode="
if "%method%"=="A" set "mode=conventional-%survey%"
if "%method%"=="B" set "mode=%prefix%cmg-model"
if "%method%"=="C" set "mode=%prefix%cmg-triquadric"
if "%method%"=="reset" (
    if not "%levels%"=="3" goto usage
    set "mode=%prefix%cmg-last-model"
)
if "%method%"=="screen" (
    if not "%levels%"=="1" goto usage
    set "mode=screen"
)
if not defined mode goto usage
pushd "%~dp0" || exit /b 1
if not defined out set "out=..\03_Results\Runs\%survey%-%method%-M%levels%"
for %%D in ("%out%") do set "out=%%~fD"
call :run
set "rc=%errorlevel%"
popd
exit /b %rc%

:run
if exist "%out%" (
    echo ERROR: Choose a new output directory. "%out%" exists. 1>&2
    exit /b 1
)
if "%survey%"=="field" for %%F in (Xdem Ydem Zdem) do if not exist "%input%\%%F.csv" (
    echo ERROR: Missing %input%\%%F.csv. See ..\README.md. 1>&2
    exit /b 1
)
rem Use the Windows hash and CSV tools without installing extra modules.
powershell.exe -NoLogo -NoProfile -NonInteractive -Command ^
    "$ErrorActionPreference='Stop';" ^
    "if ($env:CMG_THREADS -notmatch '^[1-9][0-9]*$') {throw 'CMG_THREADS must be a positive integer.'};" ^
    "function FileDigest($path) {" ^
    "  $sha=[Security.Cryptography.SHA256]::Create();" ^
    "  try { [BitConverter]::ToString($sha.ComputeHash([IO.File]::ReadAllBytes($path))).Replace('-','') } finally { $sha.Dispose() }" ^
    "};" ^
    "$pattern='../02_Data/'+$env:survey+'/*';" ^
    "foreach ($line in Get-Content inputs.sha256) {" ^
    "  $digest,$file=$line -split '  ',2;" ^
    "  if ($file -like '*.f90' -or $file -like $pattern) {" ^
    "    if ((FileDigest $file) -ne $digest) {throw ('Reference input differs: '+$file)}" ^
    "  }" ^
    "}"
if errorlevel 1 exit /b 1
if not defined FC for %%F in (ifort.exe ifx.exe gfortran.exe) do if not defined FC if not "%%~$PATH:F"=="" set "FC=%%F"
if not defined FC goto compiler
for %%F in ("%FC%") do set "compiler=%%~nF"
set "flags="
if /i "%compiler%"=="gfortran" (
    set "flags=-O3 -ffree-line-length-none -fopenmp"
    set "libs=-o mag_cmg.exe -llapack -lblas"
)
if /i "%compiler%"=="ifx" set "flags=/nologo /O2 /fp:precise /Qopenmp /heap-arrays"
if /i "%compiler%"=="ifort" set "flags=/nologo /O2 /fp:precise /Qopenmp /heap-arrays"
if not defined flags goto compiler
if /i not "%compiler%"=="gfortran" set "libs=/Qmkl:parallel /exe:mag_cmg.exe"

set "root=%CD%"
for %%D in ("%input%") do set "input=%%~fD"
set "main=main.f90"
if "%method%"=="screen" set "main=screen.f90"
mkdir "%out%" || exit /b 1
mkdir "%out%\build" || exit /b 1
if not "%method%"=="screen" copy /y "%input%\parameters.txt" "%out%\selected_parameters.txt" >nul || exit /b 1
pushd "%out%\build" || exit /b 1
echo Compiling with %compiler%...
"%FC%" %flags% "%root%\magnetic_ops.f90" "%root%\inversion.f90" ^
    "%root%\terrain.f90" "%root%\synthetic_metrics.f90" "%root%\%main%" %libs%
if errorlevel 1 (
    popd
    exit /b 1
)
popd
set "OMP_NUM_THREADS=%CMG_THREADS%"
set "MKL_NUM_THREADS=%CMG_THREADS%"
set "OPENBLAS_NUM_THREADS=%CMG_THREADS%"
set "OMP_DYNAMIC=FALSE"
set "MKL_DYNAMIC=FALSE"
set "OMP_STACKSIZE=128M"
echo Running %survey% %method% on %levels% level(s). Log: "%out%\solver.log"
pushd "%out%" || exit /b 1
if "%method%"=="screen" (
    "build\mag_cmg.exe" "%survey%" "%input%" "." "%beta%" >solver.log 2>&1
) else (
    "build\mag_cmg.exe" "%mode%" "%levels%" "%input%" "." "selected_parameters.txt" "%beta%" >solver.log 2>&1
)
if errorlevel 1 (
    popd
    echo ERROR: Inspect "%out%\solver.log". 1>&2
    exit /b 1
)
popd
if "%method%"=="screen" (
    if not exist "%out%\selected_parameters.txt" exit /b 1
    type "%out%\trials.csv"
    exit /b 0
)
powershell.exe -NoLogo -NoProfile -NonInteractive -Command ^
    "$ErrorActionPreference='Stop';" ^
    "$rows=@(Import-Csv -LiteralPath (Join-Path $env:out 'level_statistics.csv'));" ^
    "if ($rows.Count -ne [int]$env:levels) {throw 'Incomplete output.'};" ^
    "foreach ($r in $rows) {" ^
    "  Write-Host M$($r.level) ADMM $r.admm_steps CGNR $r.cgls_steps WRMS $r.final_wrms $r.status;" ^
    "  if ($r.status -ne 'converged' -or $r.cgls_capped_above_tol -ne '0') {throw 'Inspect level_statistics.csv before using these results.'}" ^
    "}"
exit /b %errorlevel%

:compiler
echo ERROR: Load ifx or ifort with oneMKL, or gfortran with LAPACK and BLAS. 1>&2
exit /b 1
:usage
call :help
exit /b 2
:help
echo Usage: run.bat synthetic^|field [A^|B^|C^|reset^|screen] [1^|2^|3] [new-output-directory]
echo Default: C on one grid. Use three grids for reset and one for screen. Set FC and CMG_THREADS if needed.
exit /b 0
