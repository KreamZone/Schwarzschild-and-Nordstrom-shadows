import matplotlib.pyplot as plt
import numpy as np
import sys
from scipy import ndimage
from scipy.ndimage import gaussian_filter
from scipy.interpolate import griddata
from matplotlib.path import Path
from matplotlib.colors import LogNorm

iteration = int(sys.argv[1])

with open(r'D:\Projects\NordstremHole\X1.txt', 'r', encoding='utf-8') as file:
    x1 = file.read().splitlines()
with open(r'D:\Projects\NordstremHole\X2.txt', 'r', encoding='utf-8') as file:
    x2 = file.read().splitlines()
with open(r'D:\Projects\NordstremHole\X3.txt', 'r', encoding='utf-8') as file:
    x3 = file.read().splitlines()

with open(r'D:\Projects\NordstremHole\Y1.txt', 'r', encoding='utf-8') as file:
    y1 = file.read().splitlines()
with open(r'D:\Projects\NordstremHole\Y2.txt', 'r', encoding='utf-8') as file:
    y2 = file.read().splitlines()
with open(r'D:\Projects\NordstremHole\Y3.txt', 'r', encoding='utf-8') as file:
    y3 = file.read().splitlines()

with open(r'D:\Projects\NordstremHole\flux1.txt', 'r', encoding='utf-8') as file:
    Fe1 = file.read().splitlines()
with open(r'D:\Projects\NordstremHole\flux2.txt', 'r', encoding='utf-8') as file:
    Fe2 = file.read().splitlines()
with open(r'D:\Projects\NordstremHole\flux3.txt', 'r', encoding='utf-8') as file:
    Fe3 = file.read().splitlines()

with open(r'D:\Projects\NordstremHole\xlast1.txt', 'r', encoding='utf-8') as file:
    xlast = file.read().splitlines()
with open(r'D:\Projects\NordstremHole\ylast1.txt', 'r', encoding='utf-8') as file:
    ylast = file.read().splitlines()

x = np.zeros(len(x1)+len(x2) + len(x3))
y = np.zeros(len(y1)+len(y2) + len(y3))
Fe = np.zeros(len(Fe1)+len(Fe2) + len(Fe3))

for i in range(len(x1)):
    x[i] = x1[i]
    y[i] = y1[i]
    Fe[i] = Fe1[i]
for i in range(len(x2)):
    x[len(x1)+i] = x2[i]
    y[len(x1)+i] = y2[i]
    Fe[len(x1)+i] = Fe2[i]
for i in range(len(x3)):
    x[len(x1)+ len(x2) + i] = x3[i]
    y[len(y1)+ len(y2) + i] = y3[i]
    Fe[len(Fe1)+ len(Fe2) + i] = Fe3[i]

grid_x, grid_y = np.mgrid[min(x):max(x):1000j, min(y):max(y):1000j]

# Интерполяция с использованием кубической интерполяции
grid_F1 = griddata((x1, y1), Fe1, (grid_x, grid_y), method='linear')
grid_F2 = griddata((x2, y2), Fe2, (grid_x, grid_y), method='linear')
grid_F3 = griddata((x3, y3), Fe3, (grid_x, grid_y), method='linear')

boundary_path = Path(np.column_stack((xlast, ylast)))

# Создаём сетку координат
points = np.column_stack((grid_x.ravel(), grid_y.ravel()))

# Определяем, какие точки внутри границы
mask_inside = boundary_path.contains_points(points).reshape(grid_x.shape)

masked_F1 = np.where(mask_inside, grid_F1, 0)

grid_F = np.where(masked_F1<2.5*1e18, grid_F2, masked_F1)

grid_F = np.nan_to_num(grid_F, nan=0.0)

fov_x = max(x) - min(x)  # поле зрения по оси x
fov_y = max(y) - min(y)  # поле зрения по оси y

# Вычисление сигма с учётом меньшего размера поля зрения

fig, axes = plt.subplots(figsize=(20, 8))


# Исходное изображение
vmin = 0
vmax = 1e21
im1 = axes.imshow(grid_F.T, extent=(min(x), max(x), min(y), max(y)), origin='lower', cmap='hot', vmin=vmin, vmax=vmax)

# Исходное изображение
aspect_ratio = fov_x / fov_y

axes.set_xlabel(r"X")
axes.set_ylabel(r"Y")
fig.colorbar(im1, ax=axes, label='Original Values')

plt.tight_layout()
#plt.plot([0, 1], [0, iteration])
filename = f"D:/Projects/NordstremHole/plot/image_{iteration}.png"
plt.savefig(filename)
plt.close()
#plt.show()
