import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation

data = pd.read_csv("C:/Users/kycheryvii/source/repos/pupu/pupu/traj3.csv")

fig, ax = plt.subplots(figsize=(5,5))
ax.set_aspect('equal')

xs = data.filter(regex=r'^x\d$')
ys = data.filter(regex=r'^y\d$')

ax.set_xlim(xs.min().min() - 1, xs.max().max() + 1)
ax.set_ylim(ys.min().min() - 1, ys.max().max() + 1)

colors = ['yo', 'bo', 'ro']
points = []
trails = []
for i, c in enumerate(colors):
    p, = ax.plot([], [], c, markersize=5, label=f'body{i}')
    t, = ax.plot([], [], c[0]+'-', linewidth=1)
    points.append(p)
    trails.append(t)
ax.legend()

def update(i):
    for idx in range(3):
        points[idx].set_data([data[f"x{idx}"][i]], [data[f"y{idx}"][i]])
        trails[idx].set_data(data[f"x{idx}"][:i+1], data[f"y{idx}"][:i+1])
    return points + trails

ani = FuncAnimation(fig, update, frames=len(data), interval=20)
plt.show()

