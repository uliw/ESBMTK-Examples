# Create figure instance and set its attributes
import matplotlib.pyplot as plt
import pandas as pd
from loscar import initialize_model
from ze_diag import pp_carbonate_chemistry, show_reservoirs
from esbmtk import DataField

# decreasing alpha reduces deep CO3 as well as TA and DIC in the surface waters increasing a does the opposite
# decreasing the rain rate lowers the CO3, and the surface water TA DIC
alpha_init = 0.3
rain_init = 6.1  # " 7.6
# rain_init = 7  # " 7.6
run_time = "10 Myr"
time_step = "1 kyr"
debug = False

M = initialize_model(
    # rain_init,
    # alpha_init,
    run_time,
    time_step,
    debug,
)

# M.read_state()
M.run()
M.save_state()
# M.sub_sample_data()
# M.save_data()
pp_carbonate_chemistry(M, ["A", "I", "P"])


def get_error(M):
    df = pd.read_excel("loscar_DIC_vs_TA.xlsx", sheet_name="loscar", index_col=2)
    # get data by index and label
    box_names = "A_sb I_sb P_sb H_sb A_db I_db P_db".split(" ")
    # df.loc['A_sb'][1]]

    yt = []
    for n in box_names:
        yt.append(df.loc[n].iloc[0])  # DIC
        yt.append(df.loc[n].iloc[1])  # TA

    yd = [  # surface box
        M.A_sb.DIC.c[-2] * 1e3,
        M.A_sb.TA.c[-2] * 1e3,
        M.I_sb.DIC.c[-2] * 1e3,
        M.I_sb.TA.c[-2] * 1e3,
        M.P_sb.DIC.c[-2] * 1e3,
        M.P_sb.TA.c[-2] * 1e3,
        M.H_sb.DIC.c[-2] * 1e3,
        M.H_sb.TA.c[-2] * 1e3,
        # Deep box
        M.A_db.DIC.c[-2] * 1e3,
        M.A_db.TA.c[-2] * 1e3,
        M.I_db.DIC.c[-2] * 1e3,
        M.I_db.TA.c[-2] * 1e3,
        M.P_db.DIC.c[-2] * 1e3,
        M.P_db.TA.c[-2] * 1e3,
    ]

    i = 0
    err = 0
    for e in yd:
        err = err + (yd[i] - yt[i]) ** 2
        i = i + 1

    return err / (len(yt) - 1)


# p_burial = M.flux_summary(filter_by="Pb", return_list=True)
# s = 0
#     s += f.fa[0]

# print(f"\n _burial {s*1E-9:.2f} Gmol/a \n")

err = get_error(M)

print(f"err = {err:.2e}")

print(f"CO2 (0) = {M.CO2_At.c[0]*1E6}")
print(f"CO2 (-2) = {M.CO2_At.c[-2]*1E6}")
# print(f"d13 Atmosphere {M.CO2_At.d[-2]}")

plt.style.use(["ggplot"])

# create the plot instances and plot some data

figure, ax = plt.subplots(nrows=2, ncols=2)  # Create a plot instance called ax
figure.set_size_inches(7.5, 7)  # Set figure size in inches
figure.set_dpi(200)  # Set resolution in dots per inch

box_names = [
    "M.A_db",
    "M.A_ib",
    "M.I_db",
    "M.I_ib",
    "M.P_db",
    "M.P_ib",
    "M.A_sb",
    "M.I_sb",
    "M.P_sb",
    "M.H_sb",
]

# ------------------- DIC versus TA --------------------------
box_names = (
    "M.A_sb,M.A_ib,M.A_db,M.I_sb,M.I_ib,M.I_db,M.P_sb,M.P_ib,M.P_db,M.H_sb".split(",")
)
mark = {
    "A_": "D",
    "I_": "s",
    "P_": "^",
    "H_": "o",
}

col = {
    "sb": "g",
    "ib": "k",
    "db": "r",
}

# plot model data
for i, n in enumerate(box_names):
    x = M.dmo[n].DIC.c[-1] * 1e3
    y = M.dmo[n].TA.c[-1] * 1e3
    ax[0, 0].plot(
        x,
        y,
        marker=mark[n[2:4]],
        markerfacecolor=col[n[-2:]],
        markeredgecolor="none",
        markersize=16,
        alpha=0.3,
    )

# get data from SS
l_data = pd.read_excel("loscar_DIC_vs_TA.xlsx", sheet_name="loscar")
# get data by index and label
# df.loc['A_sb'][1]]

x = l_data.iloc[:, 0]
y = l_data.iloc[:, 1]
lcol = l_data.iloc[:, 3]
symb = l_data.iloc[:, 4]
for i in range(len(x)):
    ax[0, 0].plot(
        x.iloc[i],
        y.iloc[i],
        marker=symb.iloc[i],
        markerfacecolor="none",
        color=lcol.iloc[i],
        markersize=10,
    )

# change plot (not figure) attributes.
# ax.set_title("My first plot")
ax[0, 0].set_xlabel(r"DIC [mmol/kg]")  #
ax[0, 0].set_ylabel(r"TA [mmol/kg]")
ax[0, 0].set_xlim(1.8, 2.5)
ax[0, 0].set_ylim(2.2, 2.5)
ax[0, 0].grid(visible=True, which="minor", color="w", linewidth=0.5)

# ------------------- M.PO4 versus \Delta^{13}C  --------------------------
# plot model data
for i, n in enumerate(box_names):
    x = M.dmo[n].PO4.c[-2] * 1e6
    y = M.dmo[n].DIC.d[-2]
    ax[0, 1].plot(
        x,
        y,
        marker=mark[n[2:4]],
        markerfacecolor=col[n[-2:]],
        markeredgecolor="none",
        markersize=16,
        alpha=0.3,
    )

l_data: pd.DataFrame = pd.read_excel("loscar_PO4_vs_d13C.xlsx")
x = l_data.iloc[:, 0]
y = l_data.iloc[:, 1]
lcol = l_data.iloc[:, 3]
symb = l_data.iloc[:, 4]
for i in range(len(x)):
    ax[0, 1].plot(
        x.iloc[i],
        y.iloc[i],
        marker=symb.iloc[i],
        markerfacecolor="none",
        color=lcol.iloc[i],
        markersize=10,
    )

ax[0, 1].invert_yaxis()
ax[0, 1].set_xlabel(r"PO$_4$ [$\mu$mol/kg]")  #
ax[0, 1].set_ylabel(r"DIC [$\delta^{13}$C [‰ VPDB]")
ax[0, 1].set_xlim(0, 3.5)
ax[0, 1].set_ylim(4, -1)
# ------------------- PO4 versus O2 --------------------------
# plot model data
for i, n in enumerate(box_names):
    x = M.dmo[n].PO4.c[-2] * 1e6
    y = M.dmo[n].O2.c[-2] * 1e6
    ax[1, 0].plot(
        x,
        y,
        marker=mark[n[2:4]],
        markerfacecolor=col[n[-2:]],
        markeredgecolor="none",
        markersize=16,
        alpha=0.3,
    )

# plot loscar data
l_data: pd.DataFrame = pd.read_excel("loscar_PO4_vs_O2.xlsx")
x = l_data.iloc[:, 0]
y = l_data.iloc[:, 1]
lcol = l_data.iloc[:, 3]
symb = l_data.iloc[:, 4]
for i in range(len(x)):
    ax[1, 0].plot(
        x.iloc[i],
        y.iloc[i],
        marker=symb.iloc[i],
        markerfacecolor="none",
        color=lcol.iloc[i],
        markersize=10,
    )

# change plot (not figure) attributes.
# ax.set_title("My first plot")
ax[1, 0].text(2.1, 250, "Deep", color="r")
ax[1, 0].text(0.2, 250, "Surface", color="g")
ax[1, 0].text(0.2, 100, "Intermediate", color="k")
ax[1, 0].text(0.2, 300, "High Latitude", color="b")
ax[1, 0].set_xlabel(r"PO$_4$ [$\mu$mol/kg]")  #
ax[1, 0].set_ylabel(r"O$_2$ [$\mu$umol/kg]")
ax[1, 0].set_xlim(0, 3.5)
ax[1, 0].set_ylim(0, 600)
ax[1, 0].grid(visible=True, which="minor", color="w", linewidth=0.5)

# ------------------- Carbonate Ion concentration --------------------------
x = [1, 2, 3]
my_xticks = ["Atlantic", "Indian", "Pacific"]
symb = ["D", "s", "^"]
y = [M.A_db.CO3.c[-2] * 1e6, M.I_db.CO3.c[-2] * 1e6, M.P_db.CO3.c[-2] * 1e6]

# model
for i, p in enumerate(x):
    ax[1, 1].plot(
        p,
        y[i],
        marker=symb[i],
        markerfacecolor="r",
        markeredgecolor="none",
        markersize=16,
        alpha=0.3,
    )

# Loscar
y = [102 * 1.046, 80 * 1.046, 70 * 1.046]
for i, p in enumerate(x):
    ax[1, 1].plot(
        x[i], y[i], markerfacecolor="none", marker=symb[i], color="r", markersize=10
    )

ax[1, 1].set_xticks(x)
ax[1, 1].set_xticklabels(my_xticks)
ax[1, 1].set_ylabel(r"Deep [CO$_3^{2-}$] [$\mu$umol/kg]")
# ax[1, 1].set_xlim(0, 3)
ax[1, 1].set_ylim(60, 110)
print("\a")

figure.tight_layout()
figure.savefig(f"loscar{alpha_init:.2f}-{rain_init:.2f}.pdf")  # save as pdf

# deltax = DataField(
#     name="deltax",
#     register=M.A_sb.DIC,
#     x1_data=M.time,
#     y1_data=[M.A_sb.DIC.d, M.CO2_At.d, M.A_db.DIC.d],
#     y1_label=["Atmosphere", "Surface", "Deep"],
#     y1_legend="depth [mbsl]",
# )

# M.plot(
#     [
#         M.A_sb.DIC,
#         M.A_ib.DIC,
#         M.A_db.DIC,
#         M.A_sb.TA,
#         M.A_ib.TA,
#         M.A_db.TA,
#         M.CO2_At,
#     ]
# )

plt.show()  # display figure

# from ze_diag import pp_carbonate_chemistry, show_reservoirs

# pp_carbonate_chemistry(M, ["A", "I", "P"])

# show_reservoirs(M)
