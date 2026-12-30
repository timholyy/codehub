import argparse
import numpy as np
import pandas as pd
import re
import bioquest as bq

in_file = "GCA_000015425.1_ASM1542v1_cds_from_genomic.fna"
out_file = "cds.fna"
ifile = open(in_file,'r')
ofile = open(out_file,'w')
# line=">lcl|CP000521.1_cds_ABO10498.2_1 [locus_tag=A1S_0001] [protein=DNA replication initiator protein] [protein_id=ABO10498.2] [location=95..1492] [gbkey=CDS]"
for line in ifile:
    if bq.st.detect(string=line,pattern=">"):
        print(line)
        new_line = bq.st.remove(string=line,pattern='(>)|(\\n)')
        idx = re.search('A1S_\d{4}',new_line).group()
        ofile.write(f">{idx} {new_line}"+"\n")
    else:
        ofile.write(line)
ifile.close()
ofile.close()