# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# Python Standard Modules

# MUGQIC Modules
from ..core.job import Job

def create(readset, output, fastqc=False):
    if fastqc is True:
        if readset.run_type =="PAIRED_END" and readset.adapter2:  # Paired end reads
            return Job(
                command="""\
`cat > {adapter_file} << END
>Adapter1\t{sequence1}
>Adapter2\t{sequence2}
END`""".format(
            adapter_file=output,
            sequence1=readset.adapter1,
            sequence2=readset.adapter2,
            )
        )
        elif readset.run_type =="SINGLE_END" and readset.adapter1:  # Single end reads
            return Job(
                command="""\
`cat > {adapter_file} << END
>Adapter1\t{sequence1}
END`""".format(
            adapter_file=output,
            sequence1=readset.adapter1,
            )
        )
    else:
        if readset.run_type =="PAIRED_END" and readset.adapter2:  # Paired end reads
            return Job(
                command="""\
`cat > {adapter_file} << END
>Adapter1\n{sequence1}
>Adapter2\n{sequence2}
END`""".format(
            adapter_file=output,
            sequence1=readset.adapter1,
            sequence2=readset.adapter2,
            )
        )
        elif readset.run_type =="SINGLE_END" and readset.adapter1:  # Single end reads
            return Job(
                command="""\
`cat > {adapter_file} << END
>Adapter1\n{sequence1}
END`""".format(
            adapter_file=output,
            sequence1=readset.adapter1,
            )
        )
