"""Reaggregate the clean single-log types identified in the dated B addendum."""
import subprocess
import sys
from pathlib import Path

alpha = ['k1_c9_1_3_0_z','k1_c12_1_5_0_z','k1_c8_1_2_0_z','k1_c14_2_2_0_z',
         'k0_c27_2_4_0_n','k1_c2_0_3_1_w','k0_c27_2_4_0_y','k1_c9_1_3_1_y',
         'k1_c8_1_2_1_n','k1_c9_1_3_1_n','k1_c11_1_4_1_n']
gamma = ['k1_c18_2_5_-1_z','k1_c18_2_4_0_z','k1_c10_1_3_0_z',
         'k1_c17_2_4_-1_z','k1_c17_2_3_0_z','k1_c19_2_5_0_z']
names = ['alpha_' + s for s in alpha] + ['gamma_' + s for s in gamma]
runner = Path(__file__).resolve().parents[1] / 'claude/numcheck/final/summary2.py'
subprocess.run([sys.executable, '-B', str(runner), *names], check=True)
