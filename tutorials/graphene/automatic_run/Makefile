GREEN=\033[0;32m
NC=\033[0m
print_ok = $(GREEN)[ OK ] $(NC)
ifndef ROOTDIR
ROOTDIR := "../../../"
export
endif

now:
	bash run

raman:
	PROJ2R_drr=1 EPIq_drr=1  bash -c  './run'


raman_from_scratch:
	SCF=1 NSCF_WANN=1 WAN_IN=1 WAN_PP=1 PW2WAN=1 WAN=1 PH=1 FOURIER_ph=1 EL_PH=1 \
	PROJ2R_drr=1 EPIq_drr=1  bash -c  './run'

linewidth:
	PROJ2R_freq=1 EPIQ_LW=1   bash -c  './run'

test_raman:
	@echo
	@echo "TEST>Running Raman calculation"
	@PROJ2R_drr=1 EPIq_drr=1  bash -c  './run'
	@echo
	@echo 'TEST>Checking that the result is the expected one'
	@cmp $(ROOTDIR)/test/graphene/graphene_drr_intensity.d $(ROOTDIR)/tutorials/graphene/results/epiq/graphene_drr_intensity.d
	@echo -e "TEST> $(print_ok)"

test_ph_freq:
	@echo
	@echo "TEST>Running phonon frequencies calculation"
	@PROJ2R_freq=1 GRID_FREQ=1   bash -c  './run'
	@echo
	@echo 'TEST>Checking that the result is the expected one'
	@echo -e "TEST> $(print_ok)"

test_na_ph_freq:
	@echo
	@echo "TEST>Running Non-adiabatic phonon frequencies calculation"
	@cp $(ROOTDIR)/test/graphene/preliminary/matdyn* $(ROOTDIR)/tutorials/graphene/results/epiq/
	@DENSE_FREQ=1 DENSE_FREQ_NA=1   bash -c  './run'
	@echo
	@echo 'TEST>Checking that the result is the expected one'
	@cmp $(ROOTDIR)/test/graphene/Extr.dyn.NA_freq.sig0.0200sigNA0.0030 $(ROOTDIR)/tutorials/graphene/results/epiq/Extr.dyn.NA_freq.sig0.0200sigNA0.0030
	@echo -e "TEST> $(print_ok)"

#~~~~~~~~~~~~~~~~~~~~~~~~~~

test_raman_docker:
	@echo
	@echo "TEST>Running Raman calculation"
	@PROJ2R_drr=1 EPIq_drr=1 DEBUG=99  bash -c  './run'
	@echo
	@echo 'TEST>Checking that the result is the expected one'
	@cmp $(ROOTDIR)/test/graphene/graphene_drr_intensity.d $(ROOTDIR)/tutorials/graphene/results/epiq/graphene_drr_intensity.d
	@echo -e "TEST> $(print_ok)"

test_ph_freq_docker:
	@echo
	@echo "TEST>Running phonon frequencies calculation"
	@PROJ2R_freq=1 GRID_FREQ=1   DEBUG=99  bash -c  './run'
	@echo
	@echo 'TEST>Checking that the result is the expected one'
	@echo -e "TEST> $(print_ok)"
  
test_na_ph_freq_docker:
	@echo
	@echo "TEST>Running Non-adiabatic phonon frequencies calculation"
	@cp $(ROOTDIR)/test/graphene/preliminary/matdyn* $(ROOTDIR)/tutorials/graphene/results/epiq/
	@DENSE_FREQ=1 DENSE_FREQ_NA=1 DEBUG=99  bash -c  './run'
	@echo
	@echo 'TEST>Checking that the result is the expected one'
	@cmp $(ROOTDIR)/test/graphene/Extr.dyn.NA_freq.sig0.0200sigNA0.0030 $(ROOTDIR)/tutorials/graphene/results/epiq/Extr.dyn.NA_freq.sig0.0200sigNA0.0030
	@echo -e "TEST> $(print_ok)"

test_linewidth_docker:
	@echo
	@echo "TEST>Running phonon linewidth calculation"
	@PROJ2R_freq=1 EPIQ_LW=1   DEBUG=99  bash -c  './run'
	@echo
	@echo 'TEST>Checking that the result is the expected one'
	@#cmp $(ROOTDIR)/test/graphene/graphene_lambda.d $(ROOTDIR)/tutorials/graphene/results/epiq/graphene_lambda.d
	@echo -e "TEST> $(print_ok)"
