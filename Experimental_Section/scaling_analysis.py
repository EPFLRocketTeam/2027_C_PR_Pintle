#%% imports
import numpy as np
import matplotlib.pyplot as plt
import CoolProp.CoolProp as CP
from IPython import get_ipython

ipython = get_ipython()
if ipython is not None:
    ipython.run_line_magic("matplotlib", "widget")

#%% inputs

D_p_ratio = np.linspace(0.25, 0.8, 100)

md_o_r = 1.57
md_f_r = 1.01

ro_o_r = 1154.0
ro_f_r = 810.0

ro_o_w = 1000
ro_f_w = 1000

dp_o_r = 4.5
dp_f_r = 4.5

si_o_r = CP.PropsSI('surface_tension', 'T', 90, 'Q', 0, 'O2')
si_f_r = CP.PropsSI('surface_tension', 'T', 360, 'Q', 0, 'Ethanol')

si_o_w = CP.PropsSI('surface_tension', 'T', 290, 'Q', 0, 'Water')
si_f_w = CP.PropsSI('surface_tension', 'T', 290, 'Q', 0, 'Water')

#%% calc

md_o_w_we = np.sqrt((ro_o_w * si_o_w) / (ro_o_r * si_o_r)) * md_o_r * D_p_ratio**1.5
md_f_w_we = np.sqrt((ro_f_w * si_f_w) / (ro_f_r * si_f_r)) * md_f_r * D_p_ratio**1.5
# md_o_w_mo = np.sqrt(ro_o_r / ro_o_w) * D_p_ratio * md_o_r
# md_f_w_mo = np.sqrt(ro_f_r / ro_f_w) * D_p_ratio * md_f_r

dp_o_w = si_o_w/si_o_r * D_p_ratio**(-1) * dp_o_r
dp_f_w = si_f_w/si_f_r * D_p_ratio**(-1) * dp_f_r

plt.figure()
# plt.title('Required Mass Flows vs. Test Setup Scale')
plt.plot(D_p_ratio, md_o_w_we, label=r'$\dot m_{H_2O,ox}$')
plt.plot(D_p_ratio, md_f_w_we, label=r'$\dot m_{H_2O,fuel}$')
# plt.plot(D_p_ratio, md_o_w_mo, label=r'$\dot m_{H_2O,ox,Mom.}$')
# plt.plot(D_p_ratio, md_f_w_mo, label=r'$\dot m_{H_2O,fuel,Mom.}$')
plt.legend()
plt.xlabel(r'$D_{p,t} / D_{p}$', fontsize=16)
plt.ylabel(r'$\dot m$ (kg/s)', fontsize=16)
plt.minorticks_on()
plt.grid(which='major', color='#dbdada', linestyle='-', alpha=0.7)
plt.grid(which='minor', color='#dbdada', linestyle=':', alpha=0.5)
plt.tick_params(axis="both", which="major", labelsize=14)
plt.tight_layout()
plt.legend(fontsize=14)
# plt.savefig('plots/scaling_analysis.png', dpi=300, bbox_inches='tight')

plt.figure()
# plt.title('Required Mass Flows vs. Test Setup Scale')
plt.plot(D_p_ratio, dp_o_w, label=r'$\Delta p_{H_2O,ox}$')
plt.plot(D_p_ratio, dp_f_w, label=r'$\Delta p_{H_2O,fuel}$')
plt.legend()
plt.xlabel(r'$D_{p,t} / D_{p}$', fontsize=16)
plt.ylabel(r'$\Delta p$ (bar)', fontsize=16)
plt.minorticks_on()
plt.grid(which='major', color='#dbdada', linestyle='-', alpha=0.7)
plt.grid(which='minor', color='#dbdada', linestyle=':', alpha=0.5)
plt.tick_params(axis="both", which="major", labelsize=14)
plt.tight_layout()
plt.legend(fontsize=14)
plt.savefig('plots/scaling_analysis_pressure.png', dpi=300, bbox_inches='tight')
