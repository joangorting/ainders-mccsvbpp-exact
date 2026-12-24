#!/bin/sh
# SPDX-License-Identifier: MIT
cd "$(dirname "$0")" && cc -O3 -mcpu=native -shared -fPIC -o libprice.dylib price.c
