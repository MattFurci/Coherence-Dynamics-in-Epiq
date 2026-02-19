#  Should be no need to change below this line
#

include ../make.sys

# -----------------------------
# Automatic version generator
# -----------------------------
VERSION_F90 = version.F90

# ---------------------------------------------------------
# 1. Capture Serial Compiler Version (F90)
# ---------------------------------------------------------
# Try --version first, fallback to -V, then 'unknown'
VAL_F90 := $(shell $(F90) --version 2>/dev/null | head -n 1)
ifeq ($(strip $(VAL_F90)),)
    VAL_F90 := $(shell $(F90) -V 2>/dev/null | head -n 1)
endif
ifeq ($(strip $(VAL_F90)),)
    VAL_F90 := unknown
endif

# ---------------------------------------------------------
# 2. Capture MPI Compiler Version (MPF90)
# ---------------------------------------------------------
# Only attempt if MPF90 variable is actually set
ifneq ($(strip $(MPF90)),)
    VAL_MPI := $(shell $(MPF90) --version 2>/dev/null | head -n 1)
    ifeq ($(strip $(VAL_MPI)),)
        VAL_MPI := $(shell $(MPF90) -V 2>/dev/null | head -n 1)
    endif
    ifeq ($(strip $(VAL_MPI)),)
        VAL_MPI := unknown
    endif
else
    VAL_MPI := N/A (MPF90 not set)
endif

# ---------------------------------------------------------
# 3. Sanitize Strings
# ---------------------------------------------------------
# Remove single quotes to prevent Fortran syntax errors
# (e.g. if compiler output contains: "Bob's Compiler")
COMPILER_F90 := $(subst ',,$(VAL_F90))
COMPILER_MPI := $(subst ',,$(VAL_MPI))

# Git variables (with quote stripping using tr)
GIT_DESCRIBE := $(shell git describe --always --dirty --tags 2>/dev/null | tr -d "'")
GIT_HASH     := $(shell git rev-parse HEAD 2>/dev/null | tr -d "'")
GIT_BRANCH   := $(shell git rev-parse --abbrev-ref HEAD 2>/dev/null | tr -d "'")
GIT_DATE     := $(shell git show -s --format=%ci HEAD 2>/dev/null | tr -d "'")
# --format=%s gets just the subject line (avoids multiline issues)
GIT_MSG      := $(shell git show -s --format=%s HEAD 2>/dev/null | tr -d "'")
BUILD_TIME   := $(shell date | tr -d "'")

# ---------------------------------------------------------
# 4. Generate Target
# ---------------------------------------------------------
.PHONY: generate_version_file
generate_version_file:
	@echo "Generating version.f90 ..."
	@echo "module version" > $(VERSION_F90).tmp
	@echo "  implicit none" >> $(VERSION_F90).tmp
	@echo "  ! Parameters" >> $(VERSION_F90).tmp
	@echo "  character(len=*), parameter :: GIT_DESCRIBE       = '$(GIT_DESCRIBE)'" >> $(VERSION_F90).tmp
	@echo "  character(len=*), parameter :: GIT_HASH           = '$(GIT_HASH)'" >> $(VERSION_F90).tmp
	@echo "  character(len=*), parameter :: GIT_BRANCH         = '$(GIT_BRANCH)'" >> $(VERSION_F90).tmp
	@echo "  character(len=*), parameter :: GIT_DATE           = '$(GIT_DATE)'" >> $(VERSION_F90).tmp
	@echo "  character(len=*), parameter :: GIT_COMMIT_SUBJECT = '$(GIT_MSG)'" >> $(VERSION_F90).tmp
	@echo "  character(len=*), parameter :: BUILD_TIME         = '$(BUILD_TIME)'" >> $(VERSION_F90).tmp
	@echo "  character(len=*), parameter :: COMPILER_F90       = '$(COMPILER_F90)'" >> $(VERSION_F90).tmp
	@echo "  character(len=*), parameter :: COMPILER_MPI       = '$(COMPILER_MPI)'" >> $(VERSION_F90).tmp
	@echo "" >> $(VERSION_F90).tmp
	@echo "contains" >> $(VERSION_F90).tmp
	@echo "" >> $(VERSION_F90).tmp
	@echo "  subroutine print_version_info(iunit)" >> $(VERSION_F90).tmp
	@echo "    use io_var, only : stdout" >> $(VERSION_F90).tmp
	@echo "    integer, intent(in), optional :: iunit" >> $(VERSION_F90).tmp
	@echo "    integer :: u" >> $(VERSION_F90).tmp
	@echo "    if (present(iunit)) then" >> $(VERSION_F90).tmp
	@echo "      u = iunit" >> $(VERSION_F90).tmp
	@echo "    else" >> $(VERSION_F90).tmp
	@echo "      u = stdout ! Standard Output" >> $(VERSION_F90).tmp
	@echo "    endif" >> $(VERSION_F90).tmp
	@echo "    write(u, '(A)')         '-------------------------------------------------------'" >> $(VERSION_F90).tmp
	@echo "    write(u, '(A,T25,A)')   ' Code Version     :', GIT_DESCRIBE" >> $(VERSION_F90).tmp
	@echo "    write(u, '(A,T25,A)')   ' Git Branch       :', GIT_BRANCH" >> $(VERSION_F90).tmp
	@echo "    write(u, '(A,T25,A)')   ' Git Hash         :', GIT_HASH" >> $(VERSION_F90).tmp
	@echo "    write(u, '(A,T25,A)')   ' Git Date         :', GIT_DATE" >> $(VERSION_F90).tmp
	@echo "    write(u, '(A,T25,A)')   ' Last Commit      :', GIT_COMMIT_SUBJECT" >> $(VERSION_F90).tmp
	@echo "    write(u, '(A,T25,A)')   ' Build Time       :', BUILD_TIME" >> $(VERSION_F90).tmp
	@echo "    write(u, '(A,T25,A)')   ' Serial Compiler  :', COMPILER_F90" >> $(VERSION_F90).tmp
	@echo "    write(u, '(A,T25,A)')   ' MPI Wrapper      :', COMPILER_MPI" >> $(VERSION_F90).tmp
	@echo "    write(u, '(A)')         '-------------------------------------------------------'" >> $(VERSION_F90).tmp
	@echo "  end subroutine print_version_info" >> $(VERSION_F90).tmp
	@echo "end module version" >> $(VERSION_F90).tmp
	@# Atomic update
	@if cmp -s $(VERSION_F90).tmp $(VERSION_F90); then \
		rm $(VERSION_F90).tmp; \
	else \
		echo "Updating $(VERSION_F90)"; \
		mv $(VERSION_F90).tmp $(VERSION_F90); \
	fi


#include make.depend
.SUFFIXES:            # Delete the default suffixes
.SUFFIXES: .x .F90 .o   # Define our suffix list



OBJS  =  constants_module.o  utility.o double_resonant_raman.o calculate_raman_kernel.o random.o \
         wannier_window_module.o read_from_wannier.o dynmatrix_tools.o header.o report.o 

OBJSIK  =  babby_to_json.o constants_module.o io_var.o version.o parallel_var.o  wannier_window_module.o utility.o noncol.o  random.o quter_standalone.o \
          timing_module.o read_from_wannier.o dynmatrix_tools.o report.o kq_points_module.o espresso_dyn_module.o\
         calculate_nonanal_dyn.o double_resonant_raman.o calculate_raman_kernel.o computing_var.o\
		 input_param.o diel_constants.o dielectric_module.o\
         ws_distance.o ws_distance_q.o ftransf.o interpolation_routines.o functions_library.o \
         io_routines.o read_ph_dynq0.o read_sym.o   control_flags.o \
        migdal_module.o FS_compute.o migdal_eliashberg_symmetric.o\
	check_on_input_migdal.o input_migdal_defaults.o\
	coh_var.o coh_init.o coh_core.o \
	dump_localized_matelem.o comms.o from_k_to_r.o disentangle.o io_matelem.o header.o \
         generate_k_points_random_on_FS.o read_k_and_q_points_to_interp.o read_q_points_from_gmat.o \
        efermi_info.o linewidth_module.o calculate_res_linewidths.o calculate_linewidths.o  phonon_frequency_grid.o \
	relaxation_module.o calculate_el_relaxation.o setup_WS_cell.o dump_matrix.o proj_on_path.o \
        invmat.o symm_base.o eqvect.o set_small_group_of_q.o star_q.o \
        phonon_frequency.o inpfile.o

OBJSIQ  =  constants_module.o  utility.o  random.o linewidth_module.o calculate_res_linewidths.o calculate_linewidths.o  \
         wannier_window_module.o timing_module.o read_from_wannier.o dynmatrix_tools.o header.o report.o \
         espresso_dyn_module.o calculate_nonanal_dyn.o double_resonant_raman.o calculate_raman_kernel.o \
         ws_distance.o ws_distance_q.o ftransf.o interpolation_routines.o kq_points_module.o functions_library.o \
         input_param.o io_routines.o io_matelem.o read_ph_dynq0.o read_sym.o 

OBJSIQME  = babby_to_json.o constants_module.o io_var.o version.o input_param.o parallel_var.o wannier_window_module.o utility.o noncol.o \
		   	  header.o random.o quter_standalone.o timing_module.o read_from_wannier.o  report.o\
          kq_points_module.o espresso_dyn_module.o calculate_nonanal_dyn.o   computing_var.o\
		  diel_constants.o dynmatrix_tools.o dielectric_module.o\
          ws_distance.o ws_distance_q.o ftransf.o interpolation_routines.o functions_library.o \
         io_routines.o read_ph_dynq0.o read_sym.o   control_flags.o \
        migdal_module.o FS_compute.o migdal_eliashberg_symmetric.o comms.o\
	check_on_input_migdal.o input_migdal_defaults.o double_resonant_raman.o calculate_raman_kernel.o\
	dump_localized_matelem.o  from_k_to_r.o disentangle.o io_matelem.o\
         generate_k_points_random_on_FS.o read_k_and_q_points_to_interp.o read_q_points_from_gmat.o \
        efermi_info.o linewidth_module.o calculate_linewidths.o  calculate_res_linewidths.o phonon_frequency_grid.o \
		transform2real.o read_aux_files.o\
	relaxation_module.o calculate_el_relaxation.o setup_WS_cell.o dump_matrix.o \
        invmat.o symm_base.o eqvect.o set_small_group_of_q.o star_q.o \
        phonon_frequency.o inpfile.o me_main.o proj_on_path.o coh_var.o coh_init.o coh_core.o

OBJAVL = constants_module.o io_var.o version.o wannier_window_module.o kq_points_module.o io_routines.o utility.o

OBJA2F = constants_module.o io_var.o version.o wannier_window_module.o kq_points_module.o io_routines.o utility.o functions_library.o



epiq:  epiq.x
	@echo "Up to date"

all :  epiq.x dos.x generate_kgrid.x generate_kgrid_tpiba.x average_lambda linewidth_path alpha2F elphmat_bin2asc \
        elphmat_modify analyse_ME_gap epsilon.x plot_ME isotropic_ME pade phonon_path

epiq.x:  $(OBJSIQME) epiq.F90 header_MPI_epiq.F90
	 $(MPF90) $(FCOPTS) -DMPI  header_MPI_epiq.F90 $(patsubst %.x,%.F90,$@)  $(LDOPTS) $(OBJSIQME)  $(LIBS) -o epiq.x 
	- ( cd ../bin ; ln -fs ../src/$@ . )

#.F90.o:
#$(F90)  $(FCOPTS) -c $<

%.o: %.F90 constants_module.o #$(patsubst %.o,%.F90,$@)
	 $(F90)  $(FCOPTS) -c $(patsubst %.o,%.F90,$@) 


comms.o :  $(patsubst %.o,%.F90,$@) constants_module.o io_var.o parallel_var.o 
	 $(MPF90)  $(FCOPTS) -DMPI  -c $(patsubst %.o,%.F90,$@) 

io_var.o :  $(patsubst %.o,%.F90,$@) constants_module.o io_var.F90
	 $(F90)  $(FCOPTS)  -c $(patsubst %.o,%.F90,$@) 

computing_var.o :  $(patsubst %.o,%.F90,$@) constants_module.o computing_var.F90
	 $(F90)  $(FCOPTS)  -c $(patsubst %.o,%.F90,$@) 

buffers.o :  $(patsubst %.o,%.F90,$@) constants_module.o io_var.o parallel_var.o input_param.o
	 $(F90)  $(FCOPTS) -I./ -c $(patsubst %.o,%.F90,$@) 

generate_kgrid_tpiba.x :  constants_module.o
	 $(F90)  $(FCOPTS)  pps/generate_kgrid_tpiba.F90 constants_module.o random.o -o $@
	- ( cd ../bin ; ln -fs ../src/$@ . )

generate_kgrid.x :  constants_module.o
	 $(F90)  $(FCOPTS)  pps/generate_kgrid.F90 constants_module.o random.o -o $@
	- ( cd ../bin ; ln -fs ../src/$@ . )

plot_ME : 
	$(F90)  $(FCOPTS)  pps/plot_ME_fs.F90 $(LDOPTS) $(LIBS) -o ../bin/plot_ME_fs.x

phonon_path : 
	$(F90)  $(FCOPTS)  pps/phonon_path.F90 $(LDOPTS) $(LIBS) -o ../bin/phonon_path.x

pade :
	$(F90)  $(FCOPTS)  pps/pade.F90 $(LDOPTS) $(LIBS) -o ../bin/pade.x

isotropic_ME : constants_module.o io_var.o
	$(F90)  $(FCOPTS)  pps/isotropic_ME.F90 $(LDOPTS) constants_module.o io_var.o $(LIBS) -o ../bin/isotropic_ME.x

analyse_ME_gap : constants_module.o
	 $(F90)  $(FCOPTS)  pps/analyse_ME_gap.F90 $(LDOPTS) constants_module.o $(LIBS) -o ../bin/analyse_ME_gap.x

average_lambda : $(OBJAVL)
	 $(F90)  $(FCOPTS)  pps/average_lambda.F90 $(LDOPTS) $(OBJAVL) $(LIBS) -o ../bin/average_lambda.x

linewidth_path : $(OBJAVL)
	 $(F90)  $(FCOPTS)  pps/linewidth_path.F90 $(LDOPTS) $(OBJAVL) $(LIBS) -o ../bin/linewidth_path.x

alpha2F : $(OBJA2F)
	 $(F90)  $(FCOPTS)  pps/alpha2F.F90 $(LDOPTS) $(OBJA2F) $(LIBS) -o ../bin/alpha2F.x

dos.x:  $(OBJSIK) others/dos.F90 others/header_MPI_dos.F90
	 $(MPF90) $(FCOPTS) others/dos.F90 -DMPI others/header_MPI_dos.F90  $(LDOPTS) $(OBJSIK)  $(LIBS) -o dos.x 
#	- ( cd ../bin ; ln -fs ../src/$@ . )

epsilon.x:  $(OBJSIK) 
	 $(MPF90) $(FCOPTS) epsilon/epsilon.F90 -DMPI epsilon/header_MPI_epsilon.F90 $(LDOPTS) $(OBJSIK) $(LIBS) -o ../bin/epsilon.x 

bcs_spintriplet:  $(OBJSIK) 
	 $(F90) $(FCOPTS) bcs_spintriplet.F90  $(LDOPTS) $(OBJSIK) $(LIBS) -o ../bin/bcs_spintriplet.x 

elphmat_bin2asc :  constants_module.o
	 $(F90)  $(FCOPTS)  elphmat_bin2asc.F90 constants_module.o -o ../bin/elphmat_bin2asc.x

elphmat_modify :  constants_module.o
	 $(F90)  $(FCOPTS)  elphmat_modify.F90 constants_module.o -o ../bin/elphmat_modify.x

clean: 
	 rm -f *.o *.mod *.MOD *.obj *.x ../bin/*.x

constants_module.o: constants_module.F90
	 $(F90) $(FCOPTS) -c constants_module.F90

parallel_var.o: parallel_var.F90 \
	  io_var.o 
	 $(MPF90) $(FCOPTS) -c parallel_var.F90

#iow90.o: iow90.F90 \
	#constants_module.o io_var.o
	 #$(F90) $(FCOPTS) -c iow90.F90

#dump_matrix.o: dump_matrix.F90 
#$(MPF90) $(FCOPTS) -c dump_matrix.F90

#io_routines.o: io_routines.F90 
#$(MPF90) $(FCOPTS) -c io_routines.F90


#read_sym.o: read_sym.F90 
#$(F90) $(FCOPTS) -c read_sym.F90

read_ph_dynq0.o: read_ph_dynq0.F90 \
	 io_var.o
	 $(F90) $(FCOPTS) -c read_ph_dynq0.F90

input_param.o: input_param.F90 \
	io_var.o utility.o espresso_dyn_module.o  \
	constants_module.o control_flags.o migdal_module.o \
	wannier_window_module.o kq_points_module.o \
	computing_var.o parallel_var.o
	 $(F90) $(FCOPTS) -c input_param.F90 

utility.o: utility.F90  constants_module.o wannier_window_module.o
	 $(F90) $(FCOPTS) -c utility.F90

#functions_library.o : functions_library.F90
#$(F90) $(FCOPTS) -c functions_library.F90

#calculate_gap: calculate_gap.F90 functions_library.F90
#$(F90) $(FCOPTS) -c calculate_gap.F90  functions_library.F90

#calculate_linewidths.o:  calculate_linewidths.F90
#$(F90) $(FCOPTS) -c calculate_linewidths.F90  

#calculate_-relaxation.o:  calculate_el_relaxation.F90
#$(F90) $(FCOPTS) -c calculate_el_relaxation.F90

#calculate_raman_kernel.o:  calculate_raman_kernel.F90
#$(F90) $(FCOPTS) -c calculate_raman_kernel.F90 double_resonant_raman.o

double_resonant_raman.o: double_resonant_raman.F90 comms.o

#wannier_window_module.o: wannier_window_module.F90
#$(F90) $(FCOPTS) -c wannier_window_module.F90

#read_from_wannier.o:  read_from_wannier.F90
#$(F90) $(FCOPTS) -c read_from_wannier.F90

#dynmatrix_tools.o: dynmatrix_tools.F90
#$(F90) $(FCOPTS) -c dynmatrix_tools.F90 

#header.o: header.F90
#$(F90) $(FCOPTS) -c header.F90

#report.o: report.F90
#$(F90) $(FCOPTS) -c report.F90

#control_flags.o: control_flags.F90
#$(F90) $(FCOPTS) -c control_flags.F90

#linewidth_module.o: linewidth_module.F90
#$(F90) $(FCOPTS) -c linewidth_module.F90

#relaxation_module.o: relaxation_module.F90
#$(F90) $(FCOPTS) -c relaxation_module.F90

#kq_points_module.o: kq_points_module.F90
#$(F90) $(FCOPTS) -c kq_points_module.F90

#espresso_dyn_module.o : espresso_dyn_module.F90
#$(F90) $(FCOPTS) -c espresso_dyn_module.F90

#timing_module.o: timing_module.F90
#$(F90) $(FCOPTS) -c timing_module.F90

#calculate_nonanal_dyn.o: calculate_nonanal_dyn.F90
#$(F90) $(FCOPTS) -c calculate_nonanal_dyn.F90

interpolation_routines.o: interpolation_routines.F90 utility.o
	 $(F90) $(FCOPTS) -c interpolation_routines.F90

#control_flags_module.o : control_flags_module.F90
#$(F90) $(FCOPTS) -c control_flags_module.F90

#disentangle.o : disentangle.F90
#$(F90) $(FCOPTS) -c disentangle.F90 

#diel_constants.o : diel_constants.F90
#$(F90) $(FCOPTS) -c diel_constants.F90 

#dielectric_module.o : dielectric_module.F90
#$(F90) $(FCOPTS) -c dielectric_module.F90 

#quter_standalone.o : quter_standalone.F90
#$(F90) $(FCOPTS)  -c quter_standalone.F90  

#input_namelist_defaults.o : input_namelist_defaults.F90
#$(F90) $(FCOPTS) -c input_namelist_defaults.F90

#check_on_input.o : check_on_input.F90
#	$(F90) $(FCOPTS) -c check_on_input.F90

from_k_to_r.o : from_k_to_r.F90
	$(MPF90) $(FCOPTS) -c from_k_to_r.F90

#dump_localized_matelem.o : dump_localized_matelem.F90
#$(F90) $(FCOPTS) -c dump_localized_matelem.F90

#migdal_module.o : migdal_module.F90
#$(F90) $(FCOPTS) -c migdal_module.F90

#migdal_eliashberg.o : migdal_eliashberg.F90
#	$(MPF90) $(FCOPTS) -c migdal_eliashberg.F90 

migdal_eliashberg_symmetric.o : migdal_eliashberg_symmetric.F90
	$(MPF90) $(FCOPTS) -c migdal_eliashberg_symmetric.F90 

#input_migdal_defaults.o : input_migdal_defaults.F90
#$(F90) $(FCOPTS) -c input_migdal_defaults.F90

#check_on_input_migdal.o : check_on_input_migdal.F90
#$(F90) $(FCOPTS) -c check_on_input_migdal.F90

#broyden.o : broyden.F90
#$(F90) $(FCOPTS) -c broyden.F90

read_k_and_q_points_to_interp.o : read_k_and_q_points_to_interp.F90
	$(MPF90) $(FCOPTS) -c read_k_and_q_points_to_interp.F90

read_q_points_from_gmat.o : read_q_points_from_gmat.F90
	$(MPF90) $(FCOPTS) -c  read_q_points_from_gmat.F90

generate_k_points_random_on_FS.o : generate_k_points_random_on_FS.F90
	$(MPF90) $(FCOPTS)  -c generate_k_points_random_on_FS.F90

random.o: random.c
	$(CC)  -O2 -c  random.c

dynmatrix_tools.o: comms.o

io_matelem.o: utility.o

# Ensure version.F90 exists/updates before compiling version.o
version.o: version.F90
	$(F90) $(FCOPTS) -c version.F90
# Hook the generation into the dependency tree
# This forces the check every time, but 'cmp' prevents the recompile
version.F90: generate_version_file

# for ibm
#        $(CC) -O2 -DRISC -c  random.c

# DO NOT DELETE
