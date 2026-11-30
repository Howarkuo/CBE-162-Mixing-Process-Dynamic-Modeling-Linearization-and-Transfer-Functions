"""CBE 162: compare unit-step responses of four transfer functions.

Dependencies: numpy, scipy, matplotlib
Run: python plot_step_responses.py
"""
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from scipy import signal

K = 1.0
T_END = 150.0
N_POINTS = 3001
t = np.linspace(0, T_END, N_POINTS)

systems = {
    "(a) Critically damped": signal.TransferFunction([K], [100, 20, 1]),
    "(b) Lead–lag": signal.TransferFunction([20 * K, K], [10, 1]),
    "(c) Overdamped": signal.TransferFunction([0.5 * K, K], [10, 11, 1]),
    "(d) Underdamped": signal.TransferFunction([K], [100, 10, 1]),
}

fig, ax = plt.subplots(figsize=(11, 6))
for name, system in systems.items():
    ti, y = signal.step(system, T=t)
    ax.plot(ti, y, linewidth=2, label=name)
    print(f"{name:25s} y(0+)={y[0]:.4f}  y({T_END:g})={y[-1]:.4f}")

ax.axhline(K, linestyle="--", linewidth=1.2, alpha=0.65, label="Final value K = 1")
ax.set(xlabel="Time (consistent model units)", ylabel="Output deviation y(t)",
       title="CBE 162 | Unit-step response comparison", xlim=(0, T_END))
ax.grid(alpha=0.3)
ax.legend()
fig.tight_layout()
output = Path(__file__).with_name("four_step_responses.png")
fig.savefig(output, dpi=180)
print(f"Saved figure: {output}")
plt.show()
