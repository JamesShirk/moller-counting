#!/bin/csh

setenv MOLLER_SOURCE_DIR "${MOLLER_REPLAY:h}"
setenv DB_DIR "$MOLLER_REPLAY/DB"
#setenv DATA_DIR /lustre24/expphy/volatile/halla/moller12gev/chandan/datafile
setenv DATA_DIR /volatile/halla/moller12gev/jshirk/data_testlab/
setenv ANALYZER_CONFIGPATH "$MOLLER_REPLAY/replay"
setenv OUT_DIR /volatile/halla/moller12gev/jshirk/testlab_rootfiles
setenv LOG_DIR /volatile/halla/moller12gev/jshirk/testlab_rootfiles

if ($?ROOT_INCLUDE_PATH) then
    setenv ROOT_INCLUDE_PATH "${MOLLER_SOURCE_DIR}:${ROOT_INCLUDE_PATH}"
else
    setenv ROOT_INCLUDE_PATH "$MOLLER_SOURCE_DIR"
endif

if ($?LD_LIBRARY_PATH) then
    setenv LD_LIBRARY_PATH "${MOLLER_SOURCE_DIR}/build:${LD_LIBRARY_PATH}"
else
    setenv LD_LIBRARY_PATH "$MOLLER_SOURCE_DIR/build"
endif
