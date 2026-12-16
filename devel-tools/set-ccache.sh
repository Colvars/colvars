if [ -z "${CCACHE}" ] && hash ccache >& /dev/null ; then
    export CCACHE=$(hash -t ccache)
fi

if [ -n "${CCACHE}" ] ; then

    if [ -d /usr/lib/ccache ] ; then
        export CCACHE_HOME=/usr/lib/ccache
    fi
    if [ -d /usr/lib64/ccache ] ; then
        export CCACHE_HOME=/usr/lib64/ccache
    fi

    if [ -z "${CCACHE_DIR}" ] || [ "x${CCACHE_DIR}" == "x/var/cache/ccache" ] ; then
        # Test for default setting in RHEL-like distributions
        if grep -sq 'CCACHE_DIR=/var/cache/ccache' /etc/profile.d/ccache.sh ; then
            if ! mktemp /var/cache/ccache/test.XXXXXX >& /dev/null ; then
                # Prevent using unwritable path inside containers
                export CCACHE_DIR=~/.ccache
            fi
        fi
    fi

    # Report cache statistics
    if ccache -sv >& /dev/null ; then
        ccache -sv
    else
        # Old versions
        ccache -s
    fi

fi
