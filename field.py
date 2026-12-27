import numpy as np

class Field:
    def __init__(self, grid):
        # Number of cubic cells in x-, y- and z-directions
        nx = grid.nx
        ny = grid.ny
        nz = grid.nz

        # global cell-size in x-, y- and z-direction
        self.dx = grid.d
        self.dy = grid.d
        self.dz = grid.d

        # number of cells in x-, y- and z-direction; TODO: this does not belong here, modify logic so that it is not needed
        self.nx = grid.nx
        self.ny = grid.ny
        self.nz = grid.nz

        # electric fields; located on cube edges
        # Ex oriented in x+ direction -> one more value than cell count in y- and z-direction
        self.Ex, self.Jx = np.zeros((nx, ny+1, nz+1)), np.zeros((nx, ny+1, nz+1))
        # Ex export field for colocated visualization
        self.Ex_exp = np.zeros((nx, ny, nz))
        # Ey oriented in y+ direction -> one more value than cell count in x- and z-direction
        self.Ey, self.Jy = np.zeros((nx+1, ny, nz+1)), np.zeros((nx+1, ny, nz+1))
        # Ey export field for colocated visualization
        self.Ey_exp = np.zeros((nx, ny, nz))
        # Ez oriented in z+ direction -> one more value than cell count in x- and y-direction
        self.Ez, self.Jz = np.zeros((nx+1, ny+1, nz)), np.zeros((nx+1, ny+1, nz))
        # Ez export field for colocated visualization
        self.Ez_exp = np.zeros((nx, ny, nz))

        # magnetic fields; located on cube faces
        # Bx oriented in x+ direction -> one more value than cell count in x-direction
        self.Hx = np.zeros((nx+1, ny, nz))
        # Bx export field for colocated visualization
        self.Hx_exp = np.zeros((nx, ny, nz))
        # By oriented in y+ direction -> one more value than cell count in y-direction
        self.Hy = np.zeros((nx, ny+1, nz))
        # By export field for colocated visualization
        self.Hy_exp = np.zeros((nx, ny, nz))
        # Bz oriented in z+ direction -> one more value than cell count in z-direction
        self.Hz = np.zeros((nx, ny, nz+1))
        # Bz export field for colocated visualization
        self.Hz_exp = np.zeros((nx, ny, nz))

        # relative permittivity; located in cube centers
        self.eps_r = np.ones((nx, ny, nz))

        # relative permeability; located on cube faces
        self.mu_r = np.ones((nx, ny, nz))