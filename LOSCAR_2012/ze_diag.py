from __future__ import annotations
import typing as tp
import numpy as np

if tp.TYPE_CHECKING:
    from esbmtk import Model, ConnectionGroup


def pp_carbonate_chemistry(M: Model, ocean_names: list) -> None:
    """Calculate the marine carbonate chemisrty based on given TA, and DIC
    data. Do so by looping over the relevant reservoirs and connections

    :param M: Model Instance
    :param ocean_names: A list withe ocean names, i.e, A, I, P
    """
    from esbmtk import carbonate_system_1_pp, carbonate_system_2_pp

    for o in ocean_names:
        # get ReservoirGroup handles
        sb = eval(f"M.{o}_sb")
        ib = eval(f"M.{o}_ib")
        db = eval(f"M.{o}_db")

        # get carbonate species in surfce an intermediate boxes
        carbonate_system_1_pp(sb)
        carbonate_system_1_pp(ib)
        # get  get carbonate species and critical depth intervals in the
        # deep box
        # get connection instance, flux scale, and export productivity
        c_name = f"Conn_{ib.name}_to_{sb.name}_PO4_mix_up"
        C: ConnectionGroup = M.connection_summary(filter_by=c_name, return_list=True)[0]
        F_PO4 = C.scale * ib.PO4.c

        # calculate CaCO3 export productivity
        af_db = db.area_dz / sb.area
        ep = F_PO4 * M.PUE * M.PC_ratio * af_db / M.rain
        carbonate_system_2_pp(db, ep)


def show_reservoirs(M: Model) -> None:
    """Show some diagnostic figures"""
    from esbmtk import DataField, get_delta

    ocean_names = ["A", "I", "P"]
    box_names = ["sb", "ib", "db"]

    m = t = l = c = 0

    for o in ocean_names:
        for b in box_names:
            m += eval(f"M.{o}_{b}.DIC.m")
            t += eval(f"M.{o}_{b}.TA.m")
            c += eval(f"M.{o}_{b}.DIC.c")
            l += eval(f"M.{o}_{b}.DIC.l")
            hco3 = eval(f"M.{o}_{b}.HCO3")
            co3 = eval(f"M.{o}_{b}.CO3")

    m += M.H_sb.DIC.m
    t += M.H_sb.TA.m
    l += M.H_sb.DIC.l

    h = c - l
    r = M.Carbon.r
    dw = get_delta(l, h, r)

    # print(
    #     f"Total DIC in PgC: {c*M,:.2f}, TA: {t[2]:.2e}, average d = {dw[-2]:.2f}"
    # )
    # print(f" Delta to Atmosphere = {M.CO2_At.d[-2] - dw[-2]:.2f}")
    num_steps = int(M.time[-1] / M.dt)
    print(f"\n Initially allocated time steps = {num_steps}, and dt = {M.dt}")
    print(
        f"finald num_steps  {len(M.CO2_At.c)} and dt = {M.time[-1]-M.time[-2]} {M.t_unit}\n"
    )
    # print(f"CO2 mass loss = {100*(M.CO2_At.m[0]-M.CO2_At.m[-1])/M.CO2_At.m[0]}")
    # print(f"CO2 conc loss = {100*(M.CO2_At.c[0]-M.CO2_At.c[-1])/M.CO2_At.c[0]}")
    # print(f"CO2 conc loss = {100*(M.CO2_At.l[0]-M.CO2_At.l[-1])/M.CO2_At.l[0]}")

    d_hplus = DataField(
        name="d_hplus",
        register=M.A_db.DIC,
        y1_data=M.A_sb.pH,
        y1_label="pH",
        y1_legend="pH",
    )

    d_A_db = DataField(
        name="d_A_db",
        register=M.A_db.DIC,
        x1_data=M.time,
        y1_data=[-M.A_db.zsat, -M.A_db.zcc, -M.A_db.zsnow.c],
        y1_label=["zsat", "zcc", "zsnow"],
        y1_legend="depth [mbsl]",
    )

    d_P_db = DataField(
        name="d_P_db",
        register=M.P_db.DIC,
        x1_data=M.time,
        y1_data=[-M.P_db.zsat, -M.P_db.zcc, -M.P_db.zsnow.c],
        y1_label=["zsat", "zcc", "zsnow"],
        y1_legend="depth [mbsl]",
    )

    d_I_db = DataField(
        name="d_I_db",
        register=M.I_db.DIC,
        x1_data=M.time,
        y1_data=[-M.I_db.zsat, -M.I_db.zcc, -M.I_db.zsnow.c],
        y1_label=["zsat", "zcc", "zsnow"],
        y1_legend="depth [mbsl]",
    )

    zcc = DataField(
        name="zcc",
        register=M.I_db.DIC,
        x1_data=M.time,
        y1_data=[
            -M.A_db.zcc,
            -M.P_db.zcc,
            -M.I_db.zcc,
        ],
        y1_label=["Atlantic", "Pacific", "Indian"],
        y1_legend="depth [mbsl]",
    )

    omega = DataField(
        name="omega",
        register=M.I_db.DIC,
        x1_data=M.time,
        y1_data=[
            -M.A_db.omega,
            -M.P_db.omega,
            -M.I_db.omega,
        ],
        y1_label=["Atlantic", "Pacific", "Indian"],
        y1_legend="depth [mbsl]",
    )

    atmosphere = DataField(
        name="atmosphere",
        register=M.I_sb.DIC,
        x1_data=M.time,
        y1_data=[M.CO2_At.c * 1e6],
        y1_label=["pCO2"],
        y1_legend="ppm",
        y2_data=[M.CO2_At.d],
        y2_label=["d13"],
        y2_legend="d13C",
        x2_data=M.time,
    )

    M.plot(
        [
            atmosphere,
            d_hplus,
            M.A_sb.DIC,
            M.A_sb.TA,
            d_A_db,
            d_P_db,
            d_I_db,
            zcc,
            omega,
        ]
    )
