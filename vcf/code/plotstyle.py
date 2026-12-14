import os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from common.seqc2 import apply_style, PALETTE, ASSAY_COLOR
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
apply_style(font_size=10, dpi=130)
COL = ASSAY_COLOR
EXTRA = PALETTE
FIG = os.environ.get('SEQC2_VCF_FIG', os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'figures')) + '/'
TAB = os.environ.get('SEQC2_VCF_TABLES', os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'tables')) + '/'
os.makedirs(FIG, exist_ok=True)
