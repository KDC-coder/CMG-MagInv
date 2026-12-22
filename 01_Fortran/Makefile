# Build the standalone solver with GNU Make. Set FC to override detection.
ifeq ($(origin FC),default)
  FC := $(shell for fc in ifort ifx gfortran; do command -v $$fc >/dev/null && { echo $$fc; break; }; done)
endif
compiler := $(notdir $(FC))
ifeq ($(compiler),gfortran)
  flags := -O3 -ffree-line-length-none -fopenmp
  libs := -llapack -lblas
else ifneq ($(filter ifort ifx,$(compiler)),)
  flags := -O3 -fp-model precise -qopenmp -heap-arrays
  libs := $(if $(filter ifx,$(compiler)),-qmkl,-mkl)
else
  $(error Load ifx or ifort with oneMKL, or gfortran with LAPACK and BLAS)
endif

# run.sh copies these common sources into a fresh build directory.
common := magnetic_ops.f90 terrain.f90 inversion.f90
.PHONY: all
all: mag_cmg mag_screen

mag_cmg: $(common) synthetic_metrics.f90 main.f90
	"$(FC)" $(flags) $^ -o $@ $(libs)

mag_screen: $(common) screen.f90
	"$(FC)" $(flags) $^ -o $@ $(libs)
