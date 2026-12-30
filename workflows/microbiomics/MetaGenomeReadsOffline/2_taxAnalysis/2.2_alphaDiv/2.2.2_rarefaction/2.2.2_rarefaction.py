from sys import argv
import pandas as pd
import rpy2.robjects as robjects
from rpy2.robjects import pandas2ri
import json

import warnings
warnings.filterwarnings("ignore")

def main(r=None):

    # pandas2ri.activate()
    
    if r:
        Data = r.main('')
    else:
        robjects.r.source(argv[2])

        Data = robjects.r.main(argv[1])
   #  print(Data)
    Data = list(map(pandas2ri.ri2py, Data))

    df = Data[0].astype({'depth': 'float'})

    result = df.set_index("treat")
    result = [
        {
            "line": treat,
            "matrix": result.loc[treat, :].values.tolist()
        } for treat in result.index.unique()
    ] 
    
    if r:
        return result
    else:
        # write json
        with open(argv[3], "w") as result_json:
            result_json.write(json.dumps(result, indent=2))
    
if __name__ == '__main__':
    main()
