import pandas as pd
import os
import sys
import requests
import re
from time import sleep
import math

path = sys.argv[1]
cello = pd.read_csv(os.path.join(path, "protein2Loc.txt"), sep='\t')
del_list = []
for i in range(cello.shape[0]):
    a = cello.iloc[i, 1].split(';')
    if "Chloroplast" in a:
        a.remove("Chloroplast")
        if(a):
            cello.iloc[i, 1] = ";".join(a)
        else:
            del_list.append(i)
cello = cello.drop(del_list, axis=0)
cello.to_csv(path_or_buf=os.path.join(path, 'protein2Loc.txt'), sep='\t', header=True, index=False, quoting=None)
