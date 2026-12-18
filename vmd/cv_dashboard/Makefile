.SILENT:

VMFILES := $(wildcard *.tcl) lib icons templates VERSION
# The compiled backend, when built (see native/CMakeLists.txt)
VMNATIVE := $(wildcard native/cvdash_native-*)
cat := $(if $(filter $(OS),Windows_NT),type,cat)
VMVERSION := $(shell $(cat) VERSION)
DIR = $(PLUGINDIR)/noarch/tcl/cv_dashboard$(VMVERSION)

bins:
win32bins:
dynlibs:
staticlibs:
win32staticlibs:

distrib:
	@echo "Copying cv_dashboard $(VMVERSION) files to $(DIR)"
	mkdir -p $(DIR) 
	cp -r $(VMFILES) $(DIR) 
	if [ -n "$(VMNATIVE)" ]; then mkdir -p $(DIR)/native && cp $(VMNATIVE) $(DIR)/native; fi

