import numpy as np
import matplotlib.pyplot as plt
from matplotlib import animation

k1=2
k2=10**3
k3=40
k4=10**3
k5=0.4
A=0.18
B=A*5
H=0.36
U=np.random.uniform()
V=np.random.uniform()
W=np.random.uniform()
u=((2*k4)/(k3*A))*U
v=((k4*k5*B)/((k3*A)**2))*V
w=(k2/(k3*A))*W
epsilon = (k5*B)/(k3*A)
epsilon2=(2*k4*k5*B)/(k2*k3*A)
q=(2*k1*k4)/(k2*k3)
f=3
h = 0.02
dx = 0.02
dy = 0.02
dt = 0.0005
Tmax = 5
#valores para los que funciona epsilon=0.2

t = np.arange(0, Tmax + dt, dt)
x = np.arange(0, 3 + dy, dy)
y = np.arange(0, 3 + dx, dx)
t_len = len(t)
x_len = len(x)
y_len = len(y)

arr = np.zeros([t_len, x_len, y_len])
Psi_sol = np.zeros([t_len, x_len, y_len])
arr[0, :, :] = np.random.rand(x_len, y_len)
Psi_sol[0, :, :] = np.random.rand(x_len, y_len)

fig, ax = plt.subplots()
im = ax.imshow(arr[0, :, :], cmap='magma', vmin=0, vmax=1)
ax.axis('off')

def update(i, arr):
    for j in range(1, x_len - 1):
        for k in range(1, y_len - 1):
            L_phi = (arr[i, j + 1, k] + arr[i, j - 1, k] + arr[i, j, k + 1] + arr[i, j, k - 1] - 4 * arr[i, j, k]) / (h ** 2)
            L_psi = (Psi_sol[i, j + 1, k] + Psi_sol[i, j - 1, k] + Psi_sol[i, j, k + 1] + Psi_sol[i, j, k - 1] - 4 * Psi_sol[i, j, k]) / (h ** 2)
            arr[i + 1, j, k] = arr[i, j, k] + dt * (
                    epsilon ** 2 * L_phi + arr[i, j, k] - arr[i, j, k] ** 2 - f * Psi_sol[i, j, k] * (
                    (arr[i, j, k] - q) / (arr[i, j, k] + q))) / epsilon
            Psi_sol[i + 1, j, k] = Psi_sol[i, j, k] + dt * (epsilon * L_psi + arr[i, j, k] - Psi_sol[i, j, k])

    # Neumann boundary conditions
    arr[i + 1, 0, :] = arr[i + 1, 1, :]
    arr[i + 1, -1, :] = arr[i + 1, -2, :]
    arr[i + 1, :, 0] = arr[i + 1, :, 1]
    arr[i + 1, :, -1] = arr[i + 1, :, -2]

    im.set_array(arr[i + 1, :, :])
    return im,

anim = animation.FuncAnimation(fig, update, frames=t_len - 1, interval=1, blit=True, fargs=(arr,))
anim.save('libro.gif', writer='pillow', fps=10)
