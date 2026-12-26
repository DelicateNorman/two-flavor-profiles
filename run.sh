#!/bin/sh
set -eu
python3 -B -c 'if not __debug__: raise RuntimeError("Enable assertions")'
for p in physical controls taylor words direct
do
  python3 -B "$p.py"
done
