APP_NAME      := photons_to_histograms

SOURCE_FILES  := main.cc
USES_RFIO     := no
USES_ORACLE   := no
USES_GFORTRAN := yes

include $(HADDIR)/hades.def.mk

HYDRA_LIBS    += -lDst

.PHONY:  default
default: clean build install

include $(HADDIR)/hades.app.mk
