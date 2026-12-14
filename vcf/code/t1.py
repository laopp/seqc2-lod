import os, sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from core import *
df=load(); SP=spikein(df); print({a:len(v) for a,v in SP.items()})
import pickle; pickle.dump(SP,open(W+'spikein.pkl','wb'))
T=truth(df)
print(T.groupby('assay').agg(n=('key','size'), med=('vafD','median'), snv=('vtype',lambda s:(s=='SNV').sum())))
M=detmatrix(df,T)
print(M.groupby(['assay','sample','ng']).det.mean().round(3))
T.to_csv(W+'truth.csv',index=False)
