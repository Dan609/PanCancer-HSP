"""PanCancer-HSP-inspired display defaults. No statistical transforms."""
import matplotlib as mpl

BLUE, RED, DARK, GREY, LIGHT = '#2563a5', '#ad3346', '#232b35', '#8390a0', '#f0f3f7'


def apply():
    mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':9.2,'axes.labelsize':10,
        'axes.labelweight':'bold','axes.titleweight':'bold','xtick.labelsize':8.5,
        'ytick.labelsize':8.5,'axes.linewidth':.6,'axes.spines.top':False,
        'axes.spines.right':False,'pdf.fonttype':42,'xtick.major.size':2.5,
        'ytick.major.size':2.5,'legend.frameon':False,'savefig.facecolor':'white'})
