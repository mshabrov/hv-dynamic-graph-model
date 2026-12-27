#!/bin/sh
# Завантажує сторонні дані IEEE RTS-96 у теку data/
set -e
cd "$(dirname "$0")/data"
curl -sSfL -o case24_ieee_rts.m https://raw.githubusercontent.com/MATPOWER/matpower/master/data/case24_ieee_rts.m
curl -sSfL -o branch.csv https://raw.githubusercontent.com/GridMod/RTS-GMLC/master/RTS_Data/SourceData/branch.csv
ls -l case24_ieee_rts.m branch.csv
