#!/bin/bash

export BRUFIT=/d/grid17/septian/brufit_dev/brufit_negative/

# Tell the system where the compiled libraries are
export LD_LIBRARY_PATH=$BRUFIT/install/lib64:$LD_LIBRARY_PATH
export DYLD_LIBRARY_PATH=$BRUFIT/install/lib64:$DYLD_LIBRARY_PATH # Required for macOS
export ROOT_INCLUDE_PATH=$BRUFIT/install/include:$ROOT_INCLUDE_PATH