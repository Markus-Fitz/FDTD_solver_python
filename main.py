import numpy as np

# import grid and field classes
from grid import Grid
from field import Field
from vtk_export import export_data

# define domain
domain = Grid(75, 150, 75, 0.005) # domain size is 37.5 x 75 x 37.5 cm
fields = Field(domain)

# define global parameters
#vacuum permittivity
eps0 = 8.8542e-12

fields.eps_r[:, 75:, :] = 2.0
fields.mu_r[:, 75:, :] = 2.0

#vacuum permeability
mu0 = 1.2566e-6

#light speed in simulation - change for maximum light speed in simulated domain!
c_max = 1/np.sqrt(eps0*mu0)

print(c_max)

#end-time of simulation in seconds - 20ns
tend = 4000*5e-12

#time-step size
dt = 5e-12

#calculation of timestep from courant number
C = dt*c_max / domain.d

# TODO: assert error if courant number is larger than
#max. desired courant number, has to be lower than ~0.577

#timesteps
tsteps = int(np.floor(tend/dt))

print("dt is set to ", dt, ". The number of timesteps is ", tsteps)

print("Courant number is ", C, ".")

#print("periods of source simulated:", tend * 1000000000)

# definition of update functions
def update_Hx(fields):
    for i in range(fields.nx + 1):
        for j in range(fields.ny):
            for k in range(fields.nz):
                # values at position (i-1/2)*dx, j*dy, k*dz are evaluated;
                # calculation is shifted half an index in negative x-direction!

                if i == 0:
                    mu_r = fields.mu_r[i, j, k]
                elif i == fields.nx:
                    mu_r = fields.mu_r[i-1, j, k]
                else:
                    mu_r = 0.5*(fields.mu_r[i-1, j, k] + fields.mu_r[i, j, k])

                fields.Hx[i, j, k] -= (dt/(mu0*mu_r))*((fields.Ez[i, j+1, k] - fields.Ez[i, j, k])/fields.dy - (fields.Ey[i, j, k+1] - fields.Ey[i, j, k])/fields.dz)

def update_Hy(fields):
    for i in range(fields.nx):
        for j in range(fields.ny+1):
            for k in range(fields.nz):
                # values at position i*dx, (j-1/2)*dy, k*dz are evaluated;
                # calculation is shifted half an index in negative y-direction!

                if j == 0:
                    mu_r = fields.mu_r[i, j, k]
                elif j == fields.ny:
                    mu_r = fields.mu_r[i, j-1, k]
                else:
                    mu_r = 0.5*(fields.mu_r[i, j-1, k] + fields.mu_r[i, j, k])
                
                fields.Hy[i, j, k] -= (dt/(mu0*mu_r))*((fields.Ex[i, j, k+1] - fields.Ex[i, j, k])/fields.dz - (fields.Ez[i+1, j, k] - fields.Ez[i, j, k])/fields.dx)
		
def update_Hz(fields):
    for i in range(fields.nx):
        for j in range(fields.ny):
            for k in range(fields.nz+1):
                # values at position i*dx, j*dy, (k-1/2)*dz are evaluated;
                # calculation is shifted half an index in negative z-direction!

                if k == 0:                                                    
                    mu_r = fields.mu_r[i, j, k]
                elif k == fields.nz:
                    mu_r = fields.mu_r[i, j, k-1]                               
                else:                                                         
                    mu_r = 0.5*(fields.mu_r[i, j, k-1] + fields.mu_r[i, j, k])

                fields.Hz[i, j, k] -= (dt/(mu0*mu_r))*((fields.Ey[i+1, j, k] - fields.Ey[i, j, k])/fields.dx - (fields.Ex[i, j+1, k] - fields.Ex[i, j, k])/fields.dy)
		
def update_Ex(fields):
    for i in range(fields.nx):
        for j in range(1, fields.ny):
            for k in range(1, fields.nz):
                # Only the inner edges can be evaluated!
                # Calculation is shifted half an index in negative y- and z-dir!

                eps_r = 0.25*(fields.eps_r[i, j-1, k-1] + fields.eps_r[i, j, k-1] + fields.eps_r[i, j-1, k] + fields.eps_r[i, j, k])

                fields.Ex[i, j, k] += (dt/(eps0*eps_r))*((fields.Hz[i, j, k] - fields.Hz[i, j-1, k])/fields.dy - (fields.Hy[i, j, k] - fields.Hy[i, j, k-1])/fields.dz - fields.Jx[i, j, k])
		
def update_Ey(fields):
    for i in range(1, fields.nx):
        for j in range(fields.ny):
            for k in range(1, fields.nz):
                # Only the inner edges can be evaluated!
                # Calculation is shifted half an index in negative x- and z-dir!

                eps_r = 0.25*(fields.eps_r[i, j-1, k-1] + fields.eps_r[i, j, k-1] + fields.eps_r[i, j-1, k] + fields.eps_r[i, j, k])

                fields.Ey[i, j, k] += (dt/(eps0*eps_r))*((fields.Hx[i, j, k] - fields.Hx[i, j, k-1])/fields.dz - (fields.Hz[i, j, k] - fields.Hz[i-1, j, k])/fields.dx - fields.Jy[i, j, k])
		
def update_Ez(fields):
    for i in range(1, fields.nx):
        for j in range(1, fields.ny):
            for k in range(fields.nz):
                # Only the inner edges can be evaluated!
                # Calculation is shifted half an index in negative x- and y-dir!

                eps_r = 0.25*(fields.eps_r[i, j-1, k-1] + fields.eps_r[i, j, k-1] + fields.eps_r[i, j-1, k] + fields.eps_r[i, j, k])

                fields.Ez[i, j, k] += (dt/(eps0*eps_r))*((fields.Hy[i, j, k] - fields.Hy[i-1, j, k])/fields.dx - (fields.Hx[i, j, k] - fields.Hx[i, j-1, k])/fields.dy - fields.Jz[i, j, k])

# interpolation calculations for E field exports
def calc_Ex_exp(fields):
    for i in range(fields.nx):
        for j in range(fields.ny):
            for k in range(fields.nz):
                fields.Ex_exp[i, j, k] = (fields.Ex[i, j, k]+fields.Ex[i, j+1, k]+fields.Ex[i, j, k+1]+fields.Ex[i, j+1, k+1])/4.0

def calc_Ey_exp(fields):
    for i in range(fields.nx):
        for j in range(fields.ny):
            for k in range(fields.nz):
                fields.Ey_exp[i, j, k] = (fields.Ey[i, j, k]+fields.Ey[i+1, j, k]+fields.Ey[i, j, k+1]+fields.Ey[i+1, j, k+1])/4.0

def calc_Ez_exp(fields):
    for i in range(fields.nx):
        for j in range(fields.ny):
            for k in range(fields.nz):
                fields.Ez_exp[i, j, k] = (fields.Ez[i, j, k]+fields.Ez[i+1, j, k]+fields.Ez[i, j+1, k]+fields.Ez[i+1, j+1, k])/4.0

# interpolation calculations for H field exports

def calc_Hx_exp(fields):
    for i in range(fields.nx):
        for j in range(fields.ny):
            for k in range(fields.nz):
                fields.Hx_exp[i, j, k] = (fields.Hx[i, j, k] + fields.Hx[i+1, j, k])/2.0

def calc_Hy_exp(fields):
    for i in range(fields.nx):
        for j in range(fields.ny):
            for k in range(fields.nz):
                fields.Hy_exp[i, j, k] = (fields.Hy[i, j, k] + fields.Hy[i, j+1, k])/2.0

def calc_Hz_exp(fields):
    for i in range(fields.nx):
        for j in range(fields.ny):
            for k in range(fields.nz):
                fields.Hz_exp[i, j, k] = (fields.Hz[i, j, k] + fields.Hz[i, j, k+1])/2.0

def apply_sources_E(fields, t):
    # sources for E fields
    f = 5e9
    w = 15          # spot radius in cells

    for x in range(-35, 35):
        for z in range(-35, 35):
            sig = np.sin(2*np.pi*f*(t+0.5*x)*dt) / np.cosh((t-100)/10)
            fields.Ex[38 + x, 1, 38 + z] = sig * np.exp(-(x**2 + z**2)/w**2)


def apply_BCs_E(fields):
    # BCs for Ex fields
    # Ex BCs for z = 0 and z = nz+1
    for i in range(fields.nx):
        for j in range(fields.ny+1):
            fields.Ex[i, j, 0] = 0.0 #fields.Ex[i, j, 1]
            #fields.Ex[i, j, fields.nz] = 0.0 #fields.Ex[i, j, fields.nz-1]
            fields.Ex[i, j, fields.nz] = -fields.Ex[i, j, fields.nz-1]

    # Ex BCs for y = 0 and y = ny+1
    for i in range(fields.nx):
        for k in range(fields.nz+1):
            fields.Ex[i, 0, k] = 0.0 #fields.Ex[i, 1, k]
            fields.Ex[i, fields.ny, k] = 0.0 #fields.Ex[i, fields.ny-1, k]

    # BCs for Ey fields
    # Ey BCs for z = 0 and z = nz+1
    for i in range(fields.nx+1):
        for j in range(fields.ny):
            fields.Ey[i, j, 0] = 0.0 #fields.Ey[i, j, 1]
            #fields.Ey[i, j, fields.nz] = 0.0 #fields.Ey[i, j, fields.nz-1]
            fields.Ey[i, j, fields.nz] = -fields.Ey[i, j, fields.nz-1]

    # Ey BCs for x = 0 and x = nx+1
    for j in range(fields.ny):
        for k in range(fields.nz+1):
            fields.Ey[0, j, k] = 0.0 #fields.Ey[1, j, k]
            fields.Ey[fields.nx, j, k] = 0.0 #fields.Ey[fields.nx-1, j, k]

    # BCs for Ez fields
    # Ez BCs for y = 0 and y = ny+1
    for i in range(fields.nx+1):
        for k in range(fields.nz):
            fields.Ez[i, 0, k] = 0.0 #fields.Ez[i, 1, k]
            fields.Ez[i, fields.ny, k] = 0.0 #fields.Ez[i, fields.ny-1, k]

    # Ez BCs for x = 0 and x = nx+1
    for j in range(fields.ny+1):
        for k in range(fields.nz):
            fields.Ez[0, j, k] = 0.0 #fields.Ez[1, j, k]
            fields.Ez[fields.nx, j, k] = 0.0 #fields.Ez[fields.nx-1, j, k]

#def apply_sources_H(fields):
    # H-sources live here

def apply_BCs_H(fields):
    # BCs for Hx
    for j in range(fields.ny):
        for k in range(fields.nz):
            fields.Hx[0, j, k] = fields.Hx[1, j, k]
            fields.Hx[fields.nx, j, k] = fields.Hx[fields.nx-1, j, k]

    # BCs for Hy
    for i in range(fields.nx):
        for k in range(fields.nz):
            fields.Hy[i, 0, k] = fields.By[i, 1, k]
            fields.Hy[i, fields.ny, k] = fields.Hy[i, fields.ny-1, k]

    # BCs for Hz
    for i in range(fields.nx):
        for j in range(fields.ny):
            fields.Hz[i, j, 0] = fields.Bz[i, j, 1]
            fields.Hz[i, j, fields.nz] = fields.Hz[i, j, fields.nz-1]

for t in range(tsteps):

    print("Simulating timestep", t)

    apply_sources_E(fields, t)

    update_Ex(fields)
    update_Ey(fields)
    update_Ez(fields)

    apply_BCs_E(fields)

    # interpolation of Ex, Ey and Ez values for Paraview export
    calc_Ex_exp(fields)
    calc_Ey_exp(fields)
    calc_Ez_exp(fields)

    #apply_sources_B(fields)

    update_Hx(fields)
    update_Hy(fields)
    update_Hz(fields)

    # interpolation of Bx, By and Bz values for Paraview export
    calc_Hx_exp(fields)
    calc_Hy_exp(fields)
    calc_Hz_exp(fields)

    filename = "timestep " + str(t)

    export_data(fields, domain, filename)