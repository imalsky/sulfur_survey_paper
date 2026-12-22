import sys
import numpy as np
import pandas as pd
d = sys.argv[1]
a = pd.read_csv(f"{d}/bootstrap_{sys.argv[2]}_{sys.argv[3]}_b20.csv").slope.to_numpy()
b = pd.read_csv(f"{d}/bootstrap_{sys.argv[2]}_{sys.argv[4]}_b20.csv").slope.to_numpy()
x = a - b
print(f"{sys.argv[3]} - {sys.argv[4]}: median {np.median(x):.2f}, std {x.std(ddof=1):.2f}, p16 {np.percentile(x,16):.2f}, p84 {np.percentile(x,84):.2f}")
