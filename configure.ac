#                                               -*- Autoconf -*-
# Process this file with autoconf to produce a configure script.

AC_PREREQ([2.63])
AC_INIT([ICHyM], [1.0.0], [fabio.disante@gmail.com])
AC_CONFIG_MACRO_DIRS([m4])

# Whether the user gave FCFLAGS: AC_PROG_FC otherwise sets a default (-g,
# plus -O2 for a GNU compiler) which is dropped below
rcm_user_fcflags=${FCFLAGS+yes}

LT_INIT
AM_INIT_AUTOMAKE([foreign])

# Checks for programs.

AC_PROG_CC
AC_PROG_FC

AC_LANG([Fortran])

AX_PROG_NF_CONFIG([NC_PREFIX=`nf-config --prefix` && NFAUTO="yes"],
                  [NC_PREFIX="${NETCDF}" && NFAUTO="no"])

if eval "test x$NFAUTO = xno"; then
  AX_PROG_NC_CONFIG([NC_PREFIX=`nc-config --prefix` && NCAUTO="yes"],
                    [NC_PREFIX="${NETCDF}" && NCAUTO="no"])
fi

AC_ARG_WITH([netcdf],
  AS_HELP_STRING([--with-netcdf],
            [Path to NetCDF installation (default: NETCDF environment)]),
  [NC_PREFIX="$withval" && NCAUTO="no"], [FAKE="no"]
)

PARALLEL="1"
AC_ARG_ENABLE(mpiserial,
  AS_HELP_STRING([--enable-mpiserial],
                 [Use the included MPI replacement library for single processor]),
  [DONOTCHECKMPI="DONOTCHECKMPI"; PARALLEL="0"]
)

DEBUG="0"
AC_ARG_ENABLE(debug,
  AS_HELP_STRING([--enable-debug],
                 [Enable debugging flags]),
  [AS_IF([test "x$enableval" != xno], [DEBUG="1"])]
)

NILE="yes"
AC_ARG_ENABLE(nile,
  AS_HELP_STRING([--disable-nile],
                 [Do not prescribe the Nile discharge (default: enabled)]),
  [AS_IF([test "x$enableval" = xno], [NILE="no"])]
)

RUNOFF="yes"
AC_ARG_ENABLE(runoff,
  AS_HELP_STRING([--disable-runoff],
                 [Do not write in the output the discharge to the sea per
                  unit area, variable runoff (default: enabled)]),
  [AS_IF([test "x$enableval" = xno], [RUNOFF="no"])]
)

AC_ARG_ENABLE(nc4,
  AS_HELP_STRING([--enable-nc4],
                 [Supply this option if you plan on using NetCDF4/HDF5 option.]),
  [NETCDF4_HDF5="1"],[NETCDF4_HDF5="0"]
)
if eval "test x$NETCDF4_HDF5 = x1"; then
  AM_CPPFLAGS="\$(DEFINE)NETCDF4_HDF5 $AM_CPPFLAGS"
  AC_SUBST(AM_CPPFLAGS)
fi

##old # Checks for libraries.
##old # FIXME: Replace `main' with a function in `-lnetcdf':
##old AC_CHECK_LIB([netcdf], [-lnetcdf])
##old # FIXME: Replace `main' with a function in `-lnetcdff':
##old AC_CHECK_LIB([netcdff], [-lnetcdff])

if test "x$DEBUG" = x1; then
  AM_CPPFLAGS="-DDEBUG $AM_CPPFLAGS"
fi

# Special Nile and Runoff on ocean for MIT !
AC_MSG_CHECKING([whether to prescribe the Nile discharge])
AC_MSG_RESULT([$NILE])
if test "x$NILE" = xyes; then
  AM_CPPFLAGS="-DNILE $AM_CPPFLAGS"
fi
AC_MSG_CHECKING([whether to write the runoff on the ocean])
AC_MSG_RESULT([$RUNOFF])
if test "x$RUNOFF" = xyes; then
  AM_CPPFLAGS="-DRUNOFF $AM_CPPFLAGS"
fi
AC_SUBST(AM_CPPFLAGS)

# Checks for header files.

# Checks for typedefs, structures, and compiler characteristics.

# Checks for library functions.

if eval "test x$NFAUTO = xyes"; then
  NC_INCLUDES="`nf-config --fflags`"
  NC_LDFLAGS=""
  NC_LIBS="`nf-config --flibs`"
else
  if eval "test x$NCAUTO = xno"; then
    NC_INCLUDES="-I$NC_PREFIX/include"
    NC_LDFLAGS="-L$NC_PREFIX/lib"
    NC_LIBS="-lnetcdf"
  else
    NCVER=`nc-config --version | cut -d " " -f 2`
    if eval "test x$NCVER = x4.0.1"; then
      NC_INCLUDES="`nc-config --fflags`"
    else
      # new netcdf library has this
      NC_INCLUDES="-I`nc-config --includedir`"
    fi
    NC_LDFLAGS=""
    NC_LIBS="`nc-config --libs`"
  fi
fi

AC_SUBST(NC_PREFIX)
AC_SUBST(NC_INCLUDES)

AC_LANG_PUSH([C])
AC_C_BIGENDIAN
AC_LANG_POP([C])
__AC_FC_NAME_MANGLING

case $ac_cv_fc_mangling in
  "lower case, underscore, no extra underscore")
    name_mangling="FORTRAN_UNDERSCORE_";;
  "lower case, no underscore")
    name_mangling="FORTRAN_SAME";;
  "upper case, no underscore")
    name_mangling="FORTRAN_CAPS_";;
  "lower case, double underscore")
    name_mangling="FORTRAN_GNUF2C";;
  "lower case, no underscore, no extra underscore")
    name_mangling="FORTRAN_SAME";;
  *)
    name_mangling="FORTRAN_MANGLING_UNKNOWN"
    AC_MSG_WARN([UNKNOWN FORTRAN NAME-MANGLING SCHEME]);;
esac

RR_PATH_NETCDF
RR_PATH_NETCDF_F90
# RR_PATH_FORTRANGIS

test "$osname"=NONE && osname=`uname -s`
OSNAME=$osname
AC_SUBST(OSNAME)

test "$machinename"=NONE && machinename=`uname -m`
fullhostname=`hostname -f`

# DEFINE VARIABLES ACCORDING TO OS AND COMPILER

if echo $osname | grep -i aix >/dev/null 2>&1; then
   SYSDEF="AIX"
fi
if echo $osname | grep -i darwin >/dev/null 2>&1; then
   SYSDEF="DARWIN"
fi
if echo $osname | grep -i unix_system_v >/dev/null 2>&1; then
   SYSDEF="UNIXSYSTEMV"
fi
if echo $osname | grep -i irix >/dev/null 2>&1; then
   SYSDEF="IRIX"
fi
if echo $osname | grep -i irix64 >/dev/null 2>&1; then
   SYSDEF="IRIX64"
fi
if echo $osname | grep -i linux >/dev/null 2>&1; then
   SYSDEF="LINUX"
fi
if echo $osname | grep -i osf1 >/dev/null 2>&1; then
   SYSDEF="OSF1"
fi
if echo $osname | grep -i super >/dev/null 2>&1; then
   SYSDEF="SUPERUX"
fi
if echo $osname | grep -i sun >/dev/null 2>&1; then
   SYSDEF="SUNOS"
fi
if echo $osname | grep -i t3e >/dev/null 2>&1; then
   SYSDEF="T3E"
fi
if echo $osname | grep -i unicos >/dev/null 2>&1; then
   SYSDEF="UNICOS"
fi
if test -z "$SYSDEF"; then
   AC_MSG_WARN([OPERATING SYSTEM UNKNOWN])
   SYSDEF="UNKNOWNOS"
fi

AM_CONDITIONAL(OSNAME_AIX, [ test x"$osname" = xAIX ] )
AM_CONDITIONAL(OSNAME_LINUX, [ test x"$osname" = xLinux ] )

AM_CONDITIONAL(CHYM_PARALLEL, [ test x"$PARALLEL" = "x1"])

# Fortran compiler vendor, from the compiler's own version banner
RCM_FC_VENDOR([$FC], [fc_vendor])
AC_MSG_CHECKING([for the Fortran compiler vendor])
AC_MSG_RESULT([$fc_vendor])
if test "$fc_vendor" = unknown; then
  AC_MSG_WARN([Fortran compiler $FC not recognised: no vendor flags
               (big-endian unformatted I/O, optimisation) are set])
fi

# Base flags: big-endian unformatted I/O
test "x$rcm_user_fcflags" = xyes || FCFLAGS=""
case $fc_vendor in
  gnu)
    CPRDEF="GNU"
    FCFLAGS="-fconvert=big-endian -fno-range-check -finline-functions \
             $FCFLAGS"
    ;;
  nag)
    CPRDEF="NAG"
    FCFLAGS="-convert=big-endian -f2018 $FCFLAGS"
    ;;
  intel_llvm|intel)
    CPRDEF="INTEL"
    FCFLAGS="-convert big_endian -assume byterecl -heap-arrays \
             -finline-functions $FCFLAGS"
    LIBS=`echo $LIBS | sed -e 's/-Wl,--as-needed//g'`
    ;;
  nvhpc)
    CPRDEF="PGI"
    FCFLAGS="-byteswapio $FCFLAGS"
    ;;
  ibm)
    CPRDEF="XLF"
    FCFLAGS="-WF,-DIBM $FCFLAGS"
    ;;
  cray)
    CPRDEF="CRAY"
    FCFLAGS="-h byteswapio $FCFLAGS"
    ;;
esac
AC_SUBST(CPRDEF)

# Debug or production flags
if test "x$DEBUG" = x1; then
  case $fc_vendor in
    gnu)
      GNUDEBUG="-O0 -g -fbacktrace -fdump-core -Wall -pedantic -Wconversion \
          -Wsurprising -Waliasing -Wampersand -Warray-bounds \
          -Wcharacter-truncation -Wuninitialized -Wline-truncation \
          -Wintrinsics-std -Wno-tabs -Wunderflow -Wunused-parameter \
          -Wno-align-commons -Wimplicit-interface -Wimplicit-procedure \
          -Wintrinsic-shadow \
          -fcheck=array-temps,bounds,do,mem,recursion,pointer"
      if test "$osname" = Linux; then
        # Newer macOS versions have a missing library problem for -pg.
        # No trap for underflow: the water of a drying cell decays to zero
        GNUDEBUG="$GNUDEBUG -pg -ffpe-trap=zero,invalid,overflow"
      fi
      FCFLAGS="$GNUDEBUG $FCFLAGS"
      ;;
    nag)
      FCFLAGS="-O0 -g -pg -mtrace=all -gline -ieee=nonstd -nan \
               -Warn=allocation -C=all $FCFLAGS"
      ;;
    intel_llvm)
      FCFLAGS="-O0 -g -traceback -warn all -check bounds,contiguous \
               -mieee-fp -fpe0 $FCFLAGS"
      ;;
    intel)
      FCFLAGS="-O0 -fpe0 -g -check all -traceback -warn all -ftz \
               -fimf-arch-consistency=true -fltconsistency -mieee-fp $FCFLAGS"
      ;;
    ibm)
      FCFLAGS="-O0 -qsuppress=1501-245 -qcheck -qflttrap=nanq,overflow \
               -qxlf2003=polymorphic -qmaxmem=-1 -qzerosize $FCFLAGS"
      ;;
    nvhpc)
      FCFLAGS="-Mbounds -Mcache_align -Mchkstk -Mdalign \
               -Mrecursive -Ktrap=divz -O0 -g \
               -gopt -traceback $FCFLAGS"
      ;;
    cray)
      FCFLAGS="-O0 -g $FCFLAGS"
      ;;
  esac
else
  case $fc_vendor in
    gnu)
      FCFLAGS="-O2 -mtune=native $FCFLAGS"
      ;;
    intel_llvm)
      FCFLAGS="-O2 -xHost -fp-model fast=2 $FCFLAGS"
      ;;
    intel)
      FCFLAGS="-O2 -fp-model fast=2 -ip $FCFLAGS"
      ;;
    ibm)
      FCFLAGS="-qsuppress=1501-245 -O2 -qstrict -qxlf2003=polymorphic \
               -qmaxmem=-1 -qzerosize $FCFLAGS"
      ;;
    nvhpc)
      FCFLAGS="-fast $FCFLAGS"
      ;;
    nag|cray)
      FCFLAGS="-O2 $FCFLAGS"
      ;;
  esac
fi

CHYM_ROOT=${PWD}
if eval "test x"$PARALLEL" = x1"; then
  ACX_MPI
else
  FORT_SIZE="real4double8"
  MPIFC=$FC
  AC_SUBST(MPIFC)
  AC_SUBST(FORT_SIZE)
  AM_CPPFLAGS="\$(DEFINE)MPI_SERIAL $AM_CPPFLAGS"
  AC_SUBST(AM_CPPFLAGS)
fi

# The model is compiled with MPIFC, the flags were chosen for FC
RCM_FC_VENDOR([$MPIFC], [mpifc_vendor])
if test "$mpifc_vendor" != "$fc_vendor"; then
  AC_MSG_WARN([MPIFC=$MPIFC is $mpifc_vendor but FC=$FC is $fc_vendor:
               the compiler flags are those for $fc_vendor])
fi

MPEUCFLAGS="\$(DEFINE)SYS$SYSDEF \$(DEFINE)CPR$CPRDEF \$(DEFINE)$name_mangling"
MPEUFCFLAGS="\$(DEFINE)SYS$SYSDEF \$(DEFINE)CPR$CPRDEF"
if test -n "$SRKDEF"; then
  MPEUCFLAGS="$MPEUCFLAGS \$(DEFINE)$SRKDEF"
  MPEUFCFLAGS="$MPEUFCFLAGS \$(DEFINE)$SRKDEF"
fi
AC_SUBST(MPEUCFLAGS)
AC_SUBST(MPEUFCFLAGS)

F90FLAGS="$FCFLAGS"
AC_SUBST(F90FLAGS)

AC_SUBST(CHYM_ROOT)
AC_PREFIX_DEFAULT(${PWD})

CPPFLAGS="$AM_CPPFLAGS"
AC_SUBST(CPPFLAGS)
SYSLIBS="$LIBS"
AC_SUBST(SYSLIBS)
##

##wait AC_SUBST(NC_INCLUDES)
##wait AC_SUBST(NC_LIBS)
##wait AC_SUBST(NC_LDFLAGS)

AC_CONFIG_HEADERS(config.h)
AC_CONFIG_FILES([Makefile])
AC_OUTPUT
