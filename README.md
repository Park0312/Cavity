# Cavity
This is for Lid-Driven exercise in 2D & 3D condition

C files are for simulating Lid-Driven Cavity exercise and MATLAB files are for analyzing results from simulation.

*Four experiments* are conducted under the 2D C code by adjusting boundary conditions.
1. Lid-Driven Cavity flow at *U_lid=1 & Re=1000*
2. Lid-Driven Cavity flow at *U_lid=1 & Re=100*
3. Lid-Driven Cavity flow at *U_lid=sin(t) & Re=100*
4. Four-Direction Lid-Driven Cavity flow at *U_lid=1 & Re=100*

All figures below were recomputed in December 2026, after the wall boundary conditions ([#2](https://github.com/Park0312/Cavity/pull/2)) and the 3D pressure equation ([#3](https://github.com/Park0312/Cavity/pull/3)) were corrected. The earlier figures and videos are kept in the [previous version of this repository](https://github.com/Park0312/Cavity/tree/980cabc) and come from the code before those corrections.

| Case | Grid | Time step | Time shown |
|---|---|---|---|
| 2D, Re=1000, U_lid=1 | 120×120 | 0.001 | figure t=100, animation t=0 to 40 |
| 2D, Re=100, U_lid=1 | 120×120 | 0.001 | animation t=0 to 12 |
| 2D, Re=100, U_lid=sin(t) | 120×120 | 0.001 | animation t=0 to 12.6 (about two periods) |
| 2D, Re=100, four moving walls | 120×120 | 0.001 | animation t=0 to 12 |
| 3D, Re=1000, U_lid=1 | 100×100×100 | 0.002 | figure t=50 |

# 2D Result at Re=1000 (U_lid = 1)

![2D cavity at Re=1000, t=100: speed with streamlines, and centerline velocities against Ghia et al. (1982)](result/2D_Re1000.png)

The largest difference from the tabulated values of Ghia et al. (1982) is 0.0045 for u and 0.011 for v.

![Animation of the 2D cavity at Re=1000 from t=0 to t=40](result/2D_Re1000.gif)

# 2D Result at Re=100 (U_lid = 1)

![Animation of the 2D cavity at Re=100 from t=0 to t=12](result/2D_Re100.gif)

# 2D Result at Re=100 (U_lid = sin(t))

![Animation of the 2D cavity with an oscillating lid, Re=100, from t=0 to t=12.6](result/2D_Re100_sin.gif)

In `2D_Cavity.c`, set `Re` to 100 and change the top wall to `u[i][N+1] = 2.0 * sin(time) - u[i][N];`.

# 2D Result at Re=100 (U_lid_clockwise = 1)

![Animation of the 2D cavity with four walls moving clockwise, Re=100, from t=0 to t=12](result/2D_Re100_four_walls.gif)

In `2D_Cavity.c`, set `Re` to 100 and change the other three walls to:

```c
u[i][0]   = -2.0 - u[i][1];    // bottom wall, u = -1
v[0][j]   =  2.0 - v[1][j];    // left wall,   v =  1
v[N+1][j] = -2.0 - v[N][j];    // right wall,  v = -1
```

# 3D Result at Re=1000 (U_lid = 1)

![3D cavity at Re=1000, t=50: speed and in-plane streamlines on the three center planes](result/3D_Re1000_planes.png)

![3D cavity at Re=1000, t=50: centerline velocities](result/3D_Re1000_centerline.png)

| Minimum on the centerline | This code (100×100×100) | [Oueslati et al. (2011)](https://comptes-rendus.academie-sciences.fr/mecanique/item/10.1016/j.crme.2011.06.002.pdf) (48×48×48) |
|---|---|---|
| u | -0.272 | -0.274 |
| v | -0.423 | -0.429 |

These results come from `3D_Cavity.c`. **The PETSc version, `PETSc_Code/PETSc_3D_Cavity.c`, has not been verified**: its pressure equation still contains an error, so its output should not be used yet.
