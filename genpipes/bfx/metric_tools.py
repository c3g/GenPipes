# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

## functions for awk tools ##

## functions for python tools ##
def extract_isize(file):
    with open(file, "r") as fd:
        lines = fd.readlines()
        for i in range(0, len(lines)):
            line = lines[i]
            if line.startswith('MEDIAN_INSERT_SIZE'):
                ne = lines[i + 1]
                isize_mean = ne.split("\t")[4]
                isize_sd = ne.split("\t")[5]
                break

    return isize_mean, isize_sd
