# All ILM candidate records (every non-reference record, any FILTER, incl. sub-threshold LowSupport ones).
# s4.py builds its Illumina Sample B panel of normals from this table. parse.py already keeps every
# ALT record, so this is the ILM slice of work/calls.csv.gz.
import os, sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from core import *
df=load()
ilm=df[df.assay=='ILM'][['assay','sample','site','ng','rep','chrom','pos','ref','alt','vaf','filt','pas','dp','ad','sf','sr','sb','nl','aq']]
ilm.to_csv(W+'ilm_allrecords.csv.gz',index=False)
print(len(ilm),'ILM records;',ilm.groupby('sample').size().to_dict())
