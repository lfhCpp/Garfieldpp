#!/bin/sh
# mesh fluence wfield [nPairs]
#
# nPairs defaults to 16000, the charge deposited by a minimum-ionising
# particle crossing the 200 um sensor. The bias voltage is a property of the
# field map, not a command line argument; it is -1000 V except for the last
# two lines (-500 V and -250 V). The temperature (241.5 K, the same for all
# of the maps) is hardcoded in cce.C.
./cce n2271_des 1e15 wfield_4e15.txt
./cce n2279_des 4e15 wfield_4e15.txt
./cce n2287_des 8e15 wfield_8e15.txt
./cce n2296_des 8e15 wfield_8e15.txt
./cce n2305_des 8e15 wfield_8e15.txt
