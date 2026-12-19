.SILENT:

VMFILES := $(wildcard *.tcl) lib icons templates VERSION
cat := $(if $(filter $(OS),Windows_NT),type,cat)
VMVERSION := $(shell $(cat) VERSION)
DIR = $(PLUGINDIR)/noarch/tcl/cv_dashboard$(VMVERSION)

# The compiled backend, a package of its own in plugins/<ARCH>/tcl: the
# dashboard works without it (its Tcl code is slower). Built when Tcl is
# configured, on these platforms. The version is that of the library
# (see native/cvdash_native.cpp).
NATIVENAME = cvdash_native
NATIVEVERSION = 1.0
NATIVEARCHS = LINUXAMD64 LINUXARM64 MACOSXARM64 MACOSXX86_64 WIN64 WINARM64

COMPILEDIR = ../compile
ARCHDIR = $(COMPILEDIR)/lib_$(ARCH)/tcl/$(NATIVENAME)$(NATIVEVERSION)
# (the rounding of the Tcl code)
NATIVEFLAGS = -std=c++11 -fno-fast-math -ffp-contract=off
NATIVELIBS =
ifneq ($(filter WIN%,$(ARCH)),)
NATIVEFLAGS =
endif
ifneq ($(filter LINUX%,$(ARCH)),)
NATIVELIBS = -lstdc++
endif

ifdef TCLLIB
ifdef TCLINC
ifdef TCLLDFLAGS
ifneq ($(filter $(ARCH),$(NATIVEARCHS)),)
TARGETS = $(ARCHDIR)/$(NATIVENAME).so
endif
endif
endif
endif

bins:
win32bins:
dynlibs: $(TARGETS)
staticlibs:
win32staticlibs:

$(ARCHDIR)/$(NATIVENAME).o: native/cvdash_native.cpp
	mkdir -p $(ARCHDIR)
	$(CXX) $(CXXFLAGS) $(NATIVEFLAGS) $(TCLINC) -c native/cvdash_native.cpp $(COPTO)$@

$(ARCHDIR)/$(NATIVENAME).so: $(ARCHDIR)/$(NATIVENAME).o
	if [ -n "$(TCLSHLD)" ]; \
	then $(TCLSHLD) $(LOPTO)$@ $< $(TCLLIB) $(TCLLDFLAGS) $(LDFLAGS) $(NATIVELIBS); \
	else $(SHLD) $(LOPTO)$@ $< $(TCLLIB) $(TCLLDFLAGS) $(LDFLAGS) $(NATIVELIBS); \
	fi

distrib:
	@echo "Copying cv_dashboard $(VMVERSION) files to $(DIR)"
	mkdir -p $(DIR) 
	cp -r $(VMFILES) $(DIR) 
	for localname in `find $(COMPILEDIR) -path '*/$(NATIVENAME)$(NATIVEVERSION)/$(NATIVENAME).so' -print 2>/dev/null` ; do \
		pluginname=`echo $$localname | sed s/..\\\/compile\\\/lib_// `; \
		dir=`dirname $(PLUGINDIR)/$$pluginname`; \
		mkdir -p $$dir && cp $$localname native/pkgIndex.tcl $$dir || exit 1; \
	done
