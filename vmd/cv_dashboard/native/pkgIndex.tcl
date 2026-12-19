# The compiled backend of the Colvars Dashboard, as installed with VMD's
# plugins: plugins/<ARCH>/tcl/cvdash_native<version>/ (see ../Makefile).
package ifneeded cvdash_native 1.0 [list load [file join $dir cvdash_native.so] Cvdash_native]
