from pyevtk.hl import imageToVTK

def export_data(field, grid, path):

    d = grid.d
    Ex = field.Ex_exp
    Ey = field.Ey_exp
    Ez = field.Ez_exp

    Hx = field.Hx_exp
    Hy = field.Hy_exp
    Hz = field.Hz_exp

    imageToVTK(
        str("output/" + path),
        spacing = (d,d,d),
        pointData = {
            "E_x": Ex,
            "E_y": Ey,
            "E_z": Ez,

            "H_x": Hx,
            "H_y": Hy,
            "H_z": Hz,
        }
    )