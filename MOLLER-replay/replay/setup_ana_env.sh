#!/bin/sh

## Source after mollerenv.sh to configure MOLLER analyzer paths.

if [ -z "${MOLLER_REPLAY:-}" ]; then
    if [ -n "${MOLLER:-}" ]; then
        MOLLER_REPLAY="$(dirname "$MOLLER")/MOLLER-replay"
        export MOLLER_REPLAY
    else
        printf '%s\n' "Set MOLLER_REPLAY or source mollerenv.sh first." >&2
        return 1 2>/dev/null || exit 1
    fi
fi

MOLLER_SOURCE_DIR=$(CDPATH= cd "$(dirname "$MOLLER_REPLAY")" && pwd)
export MOLLER_SOURCE_DIR

export DB_DIR="$MOLLER_REPLAY/DB"
export DATA_DIR=$HOME/sbs/data
export ANALYZER_CONFIGPATH="$MOLLER_REPLAY/replay"
export OUT_DIR=$HOME/sbs/Rootfiles
export LOG_DIR=/$(hostname -s)/work1/logs
export ROOT_INCLUDE_PATH="$MOLLER_SOURCE_DIR${ROOT_INCLUDE_PATH:+:$ROOT_INCLUDE_PATH}"
export LD_LIBRARY_PATH="$MOLLER_SOURCE_DIR/build${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
