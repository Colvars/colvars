#!/bin/bash

# Create configuration files for Colvars regression tests that only use features shared between codes.
# Colvars config files are copied by this script in a code-specific folder working directory (e.g. namd/tests/library).

WORKDIR=${PWD}
if [ -n "${1}" ] ; then
    if [ -d ${1} ] ; then
        WORKDIR=${1}
    else
        echo "Directory ${1} does not exist"
        exit 1
    fi
fi
echo "Using working directory $WORKDIR"

# Create a directory (or find an existing one) and set the variable $dirname
create_test_dir() {

    local workdir=${WORKDIR%/}

    if [ ${workdir##*/} == "input_files" ] ; then
        # In input_files, look for directory without numerical prefix
        existing_dir=$(find "$workdir" -maxdepth 1 -type d -name "${1}" -print -quit)
    else
        # Otherwise look for directory with numerical prefix
        existing_dir=$(find "$workdir" -maxdepth 1 -type d -name "[0-9][0-9][0-9]_${1}" -print -quit)
    fi
    if [ -n "$existing_dir" ]; then
        dirname="$existing_dir"
        return
    fi

    if [ ${workdir##*/} == "input_files" ] ; then
        # Newer version, run by CMake
        dirname="${workdir}/"$1
    else
        # Older version, run by homegrown script that needs a numbered prefix
        dirname="${workdir}/"`printf %03d ${n_test}`_$1
    fi

    mkdir -p ${dirname}/AutoDiff && \
        echo "Created new directory $dirname"
}


write_colvars_config() {
    local workdir=${WORKDIR%/}
    local colvar=$1
    local bias=$2
    local filename=$3
    if [ -z "${filename}" ] ; then
        filename=${dirname}/test.in
    fi

    echo 'colvarsTrajFrequency 1' > "${filename}"
    echo 'colvarsRestartFrequency 10' >> "${filename}"
    cat indexfile.in >> "${filename}"
    echo '' >> ${filename}
    cat ${colvar}.in >> "${filename}"
    if [ "x$bias" != "x" ] ; then
        echo '' >> ${filename}
        cat ${bias}.in >> "${filename}"
    fi
    if [ ${workdir##*/} == "input_files" ] ; then
        # Remove directory prefix
        sed -i 's/..\/Common\///' "${filename}"
        # Functional tests do not support outputVelocity
        sed -i '/outputVelocity/d' "${filename}"
    else
         # Activate gradient debugging only in functional tests
        sed -i '/debugGradients/d' "${filename}"
    fi
}

dirname=''
n_test=0

m4 < harmonic.in.m4 > harmonic-fixed.in
m4 -Dcenters_moving_half < harmonic.in.m4 > harmonic-centers-moving.in
m4 -Dcenters_moving_full < harmonic.in.m4 > harmonic-centers-moving-full.in
m4 -Dcenters_moving_stages < harmonic.in.m4 > harmonic-centers-moving-stages.in


m4 -Dti_pmf < harmonic.in.m4 > harmonic-fixed-ti.in
m4 -Dti_pmf -Dcenters_moving_half < harmonic.in.m4 > harmonic-centers-moving-ti.in


for colvar in "distance" ; do
    for bias in \
        "abmd" \
        "harmonic-fixed" \
        "harmonic-centers-moving" \
        "harmonic-centers-moving-full" \
        "harmonic-centers-moving-stages" \
        "harmonic-k-moving" \
        "harmonic-k-moving-stages" \
        "harmonicwalls-upper-fixed" \
        "harmonicwalls-both-fixed" \
        "harmonicwalls-k-moving" \
        "harmonicwalls-upper-k-moving" \
        "harmonicwalls-upper-k-moving-decoupling" \
        "harmonicwalls-both-k-moving" \
        "harmonicwalls-upper-moving" \
        "harmonicwalls-upper-moving-staged" \
        "linear-fixed" \
        "linear-k-moving" \
        ; do
        create_test_dir ${colvar}_${bias}
        write_colvars_config ${colvar} ${bias}
    done
done

create_test_dir "distance_histogram-customgrid"
write_colvars_config "distance" "histogram-customgrid"

create_test_dir "dihedral_histogram-customgrid-periodic"
write_colvars_config "dihedral" "histogram-customgrid-periodic"

create_test_dir "distance-dihedral_histogram2d-periodic"
write_colvars_config "distance-dihedral_histogram2d-periodic"

create_test_dir "distance-dihedral_histogram2d-periodic-customgrid"
write_colvars_config "distance-dihedral_histogram2d-periodic-customgrid"

create_test_dir "distancewalls"
write_colvars_config "distance" "harmonicwalls-fixed"
write_colvars_config "distancewalls" "" ${dirname}/test.legacy.in

create_test_dir "distancewalls-compatible"
write_colvars_config "distancewalls" ""

create_test_dir "dihedralwalls"
write_colvars_config "dihedral" "harmonicwalls360angle-fixed"
write_colvars_config "dihedralwalls" "" ${dirname}/test.legacy.in

create_test_dir "distance-wall-bypassExtended-off"
if echo ${WORKDIR} | grep -q namd ; then
    # The NAMD input file differs from this template
    write_colvars_config "distance-extended" "harmonicwalls-bypassExtended-off-namd"
else
    write_colvars_config "distance-extended" "harmonicwalls-bypassExtended-off"
fi

# Tests for each colvar without a bias
for colvar in \
    "distance" \
    ; do
    create_test_dir ${colvar}
    write_colvars_config ${colvar} ""
    # if [ -f ${colvar}-fitgroup.in ] ; then
    #     create_test_dir ${colvar}-fitgroup_${bias}
    #     write_colvars_config ${colvar}-fitgroup ${bias}
    #     m4 -DfittingGroup=refPositionsGroup < ${colvar}-fitgroup.in > ${colvar}-refposgroup.in
    #     write_colvars_config ${colvar}-refposgroup ${bias} ${dirname}/test.legacy.in
    # fi
done

create_test_dir "distance-extended"
write_colvars_config "distance-extended" ""

# FK-eABF tests: the library tests (no forces) and NAMD, which has the references.  They are
# not generated for LAMMPS, which would need its own references.
if ! echo ${WORKDIR} | grep -q lammps ; then

# FK-eABF on an extended-Lagrangian colvar.  The library tests run five steps, so their
# versions refresh the applied field every two; the NAMD version also writes the history
# that its reload test reads.
create_test_dir "distance-extended_fk"
if echo ${WORKDIR} | grep -q namd ; then
    write_colvars_config "distance-extended" "fk-namd"
else
    write_colvars_config "distance-extended" "fk"
fi

# FK-eABF on two extended dihedrals (periodic axes; their kernels do not cover a whole
# period, so the zero-mean gauge stays zero: see the next test).  The NAMD version also
# uses a biasFactor above 1 (it needs the NVT thermostat of the NAMD test wrappers), with
# narrow kernels deposited at every step: its 100-step first run reaches the 64 samples
# and 8 kernels at which the exploration force is switched on.  Its restart computes the
# density scale of that force on several threads, which must reproduce the serial result.
create_test_dir "dihedral2-extended_fk"
if echo ${WORKDIR} | grep -q namd ; then
    write_colvars_config "dihedral2-extended" "fk-2d-namd"
    write_colvars_config "dihedral2-extended" "fk-2d-namd" ${dirname}/test.restart.in
    echo 'smp inner_loop' >> ${dirname}/test.restart.in
else
    write_colvars_config "dihedral2-extended" "fk-2d"
fi

# FK-eABF on an extended dihedral with a soft spring, which a moving restraint drags
# through about half of the period: from step 60 on, the kernels cover the whole period
# within their cutoff, and the zero-mean gauge changes the applied force.  NAMD only: the
# library test driver resets each extended coordinate to its colvar value every frame.
if echo ${WORKDIR} | grep -q namd ; then
    create_test_dir "dihedral-extended-soft_fk-gauge"
    write_colvars_config "dihedral-extended-soft" "fk-gauge-namd"
fi

# FK-eABF on an extended dihedral and an ordinary distance with boundaries and walls; in
# NAMD the total force of the distance arrives one step late, so samples are completed on
# the next step.  GROMACS does not provide total forces, so the test is not created there.
if ! echo ${WORKDIR} | grep -q gromacs ; then
    create_test_dir "dihedral-extended-distance_fk"
    write_colvars_config "dihedral-extended-distance" "fk-mixed"
fi

fi

create_test_dir "distance-runave"
write_colvars_config "distance-runave" ""

 #  Velocity autocorrelation and correlation functions are not available in functional tests
if [[ ! "$WORKDIR" =~ input_files/?$ ]] ; then
    create_test_dir "distance-autocorrfunc"
    write_colvars_config "distance-autocorrfunc" ""

    create_test_dir "distance-corrfunc"
    write_colvars_config "distance-corrfunc" ""
fi

for colvar in "distance-grid" ; do
    for bias in \
        "harmonic-fixed" \
        "harmonic-centers-moving" \
        "harmonic-fixed-ti" \
        "harmonic-centers-moving-ti" \
        "harmonic-k-moving" \
        "histogram" \
        "histogram-customgrid" \
        "abf" \
        "abf-customgrid" \
        "metadynamics" \
        "metadynamics-sigmas" \
        "metadynamics-wt" \
        "metadynamics-ti" \
        ; do
        create_test_dir ${colvar}_${bias}
        write_colvars_config ${colvar} ${bias}
    done
done

create_test_dir "distance-grid-expand_metadynamics"
write_colvars_config "distance-grid-expand" "metadynamics"

create_test_dir "distance-grid_metadynamics-rebin"
write_colvars_config "distance-grid" "metadynamics-keephills"
write_colvars_config "distance-grid-finer" "metadynamics-keephills-rebingrids" ${dirname}/test.restart.in

create_test_dir "distance-grid_metadynamics-rebinfromgrids"
write_colvars_config "distance-grid" "metadynamics-new"
write_colvars_config "distance-grid-finer" "metadynamics-rebingrids" ${dirname}/test.restart.in

create_test_dir "distance_metadynamics-customgrid"
write_colvars_config "distance" "metadynamics-customgrid"

colvar="distance-extended-grid"
for bias in "histogram" "histogram-bypassExtended"; do
    create_test_dir ${colvar}_${bias}
    write_colvars_config ${colvar} ${bias}
done

m4 -Daxis < distancez.in.m4 > distancez-axis.in
m4 -Daxis -Dfitgroup < distancez.in.m4 > distancez-axis-fitgroup.in
m4 < distancez.in.m4 > distancez.in
m4 -Dfitgroup < distancez.in.m4 > distancez-fitgroup.in
m4 -Daxis -DdistanceZ=distanceXY < distancez.in.m4 > distancexy-axis.in

# Do not regenerate those to keep debugGradients line, absent from orientation.in
# m4 -Dorientation=orientationAngle < orientation.in > orientationangle.in
# m4 -Dorientation=orientationAngle < orientation-fitgroup.in > orientationangle-fitgroup.in
# m4 -Dorientation=orientationProj  < orientation.in > orientationproj.in
# m4 -Dorientation=orientationProj  < orientation-fitgroup.in > orientationproj-fitgroup.in

# Tests of individual collective variables
for colvar in \
    "angle" \
    "dihedral" \
    "coordnum" "coordnum-group2centeronly" "coordnum-pairlist" "coordnum-pairlist-large" \
    "coordnum-aniso" "coordnum-aniso-pairlist" \
    "groupcoord" "groupcoord-aniso" \
    "dipoleangle" "dipolemagnitude" \
    "distancez" "distancez-fitgroup" \
    "distancez-axis" "distancez-axis-fitgroup" \
    "distancexy-axis" \
    "distanceinv" \
    "distance-coeffs" \
    "gyration" \
    "hbond" \
    "inertia" \
    "inertiaz" \
    "rmsd" \
    "rmsd_sym" \
    "eigenvector" \
    "eigenvector-difference" \
    "eigenvector-normalized" \
    "tilt" \
    "spinangle" \
    "selfcoordnum" "selfcoordnum-pairlist" "selfcoordnum-pairlist-large" \
    "torchann-dihedral" \
    "orientationangle" "orientationproj" \
    "polar" \
   ; do
    for bias in \
        "harmonic-fixed" \
        ; do
        create_test_dir ${colvar}_${bias}
        write_colvars_config ${colvar} ${bias}
        if [ -f ${colvar}-fitgroup.in ] ; then
            create_test_dir ${colvar}-fitgroup_${bias}
            write_colvars_config ${colvar}-fitgroup ${bias}
            m4 -DfittingGroup=refPositionsGroup < ${colvar}-fitgroup.in > ${colvar}-refposgroup.in
            write_colvars_config ${colvar}-refposgroup ${bias} ${dirname}/test.legacy.in
        fi
    done
done

colvar="orientation"
for bias in "harmonic-ori-fixed" "harmonic-ori-moving" ; do
create_test_dir ${colvar}_${bias}
write_colvars_config ${colvar} ${bias}
if [ -f ${colvar}-fitgroup.in ] ; then
    create_test_dir ${colvar}-fitgroup_${bias}
    write_colvars_config ${colvar}-fitgroup ${bias}
    m4 -DfittingGroup=refPositionsGroup < ${colvar}-fitgroup.in > ${colvar}-refposgroup.in
    write_colvars_config ${colvar}-refposgroup ${bias} ${dirname}/test.legacy.in
fi
done


create_test_dir customfunction_harmonic-fixed
write_colvars_config customfunction_harmonic-fixed ""


colvar="distancevec"
bias="harmonic-dvec-fixed"
create_test_dir ${colvar}_${bias}
write_colvars_config ${colvar} ${bias}
if [ -f ${colvar}-fitgroup.in ] ; then
    create_test_dir ${colvar}-fitgroup_${bias}
    write_colvars_config ${colvar}-fitgroup ${bias}
    m4 -DfittingGroup=refPositionsGroup < ${colvar}-fitgroup.in > ${colvar}-refposgroup.in
    write_colvars_config ${colvar}-refposgroup ${bias} ${dirname}/test.legacy.in
fi

colvar="distancedir"
for bias in "harmonic-ddir-fixed" "harmonic-ddir-moving" ; do
    create_test_dir ${colvar}_${bias}
    write_colvars_config ${colvar} ${bias}
done
bias="harmonic-ddir-fixed"
create_test_dir ${colvar}-fitgroup_${bias}
write_colvars_config ${colvar}-fitgroup ${bias}

colvar="eulerangles_ext"
bias="abf2d_euler"
create_test_dir ${colvar}_${bias}
write_colvars_config ${colvar} ${bias}

colvar="eulerangles_ext"
bias="abf2d_euler_weighted"
create_test_dir ${colvar}_${bias}
write_colvars_config ${colvar} ${bias}


# Variables that are not available in functional tests
# dihedralPC is covered by protein_cvs
if [[ ! "$WORKDIR" =~ input_files/?$ ]] ; then
    colvar="dihedralPC"
    bias="abf2d"
    create_test_dir ${colvar}_${bias}
    write_colvars_config ${colvar} ${bias}

    colvar="dihedralPC"
    bias="metadynamics-2d"
    create_test_dir ${colvar}_${bias}
    write_colvars_config ${colvar} ${bias}
fi

colvar="distancepairs"
bias="linear-distancepairs"
create_test_dir ${colvar}_${bias}
write_colvars_config ${colvar} ${bias}

colvar="distancepairs"
bias="histogramrestraint-dp"
create_test_dir ${colvar}_${bias}
write_colvars_config ${colvar} ${bias}

colvar="eulerangles"
bias="harmonic-fixed-euler"
create_test_dir ${colvar}_${bias}
write_colvars_config ${colvar} ${bias}

for colvar in \
    "protein_cvs" \
    ; do
    create_test_dir ${colvar}
    write_colvars_config ${colvar} ""
done


# Nested CVs (the path file is only available in functional tests)
if [[ "$WORKDIR" =~ input_files/?$ ]] ; then
    for colvar in \
        "linearcombination-coordnum" \
        "gspathcv-coordnum" \
        "gspathcv-coordnum-nodebug" \
        "aspathcv-coordnum" \
        "gzpathcv-coordnum" \
        "azpathcv-coordnum" \
        ; do
        create_test_dir ${colvar}_harmonic-fixed
        write_colvars_config ${colvar} harmonic-fixed
    done
fi


# TODO uncomment this and the add two-dimensional regtests
# # Generate two-variables versions of bias configurations
# for bias in "harmonic-fixed" \
#     "harmonic-centers-moving" \
#     "harmonic-k-moving" \
#     "abf" \
#     "metadynamics" \
#     ; do
#     cat ${bias}.in \
#         | sed 's/colvars        one/colvars        one two/' \
#         | sed 's/centers        0.0/centers        0.0 0.0/' \
#         | sed 's/targetCenters  0.1/targetCenters  0.1 0.1/' \
#         > ${bias}-2.in

