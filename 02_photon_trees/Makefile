APP_NAME      := exp_sim_to_photons

SOURCE_FILES  := main.cc
USES_RFIO     := no
USES_ORACLE   := no
USES_GFORTRAN := yes

include $(HADDIR)/hades.def.mk

HYDRA_LIBS    += -lDst

.PHONY:  default
default: clean build install

include $(HADDIR)/hades.app.mk
