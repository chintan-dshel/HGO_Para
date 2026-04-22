"""
generate_10e_decks.py — Stage 10E deck generator.

Produces one _0000.rad (Starter) + _0001.rad (Engine) pair per parameter set,
written to 03_models/stage10e_fe_confirmation/<run_id>/.

Mesh, BCs, loading, and output configuration are identical to Stage 6.
Only the LAW42 matrix stiffness (Mu_1 = 2c) and fiber FUNCT/2 table (k1, k2) vary.
All runs use kappa=0 (Path 2 constraint: FE decomposition does not support kappa).
"""

import numpy as np
import os

MODELS_ROOT = r"D:\AI_Projects\research\03_models\stage10e_fe_confirmation"

RUNS = [
    {"run_id": "run01", "c": 0.5e6,  "k1":  50.0e6, "k2":  20.0, "notes": "Canonical baseline"},
    {"run_id": "run02", "c": 0.1e6,  "k1":  50.0e6, "k2":  20.0, "notes": "Low c (c-irrelevance check)"},
    {"run_id": "run03", "c": 5.0e6,  "k1":  50.0e6, "k2":  20.0, "notes": "High c (c-irrelevance check)"},
    {"run_id": "run04", "c": 0.5e6,  "k1":  10.0e6, "k2":  20.0, "notes": "Low k1"},
    {"run_id": "run05", "c": 0.5e6,  "k1": 200.0e6, "k2":  20.0, "notes": "High k1"},
    {"run_id": "run06", "c": 0.5e6,  "k1":  50.0e6, "k2": 200.0, "notes": "High k2 (exponential saturation)"},
]

# ── mesh constants (identical to Stage 6) ─────────────────────────────────────
NX, NY, NZ = 4, 4, 8
LX, LY, LZ = 1.0e-3, 1.0e-3, 10.0e-3
A0 = LX * LY                   # 1e-6 m²
RHO    = 1100.0                 # kg/m³
NU     = 0.49
ALPHA1 = 2.0                    # neo-Hookean exponent
A_BAR       = 4.0e-8            # m² per spring (25 springs × A_BAR = A0 → V_f=1.0)
MASS_SPR    = 1.0e-9
INERTIA_SPR = 1.0e-20
DISP_MAX = 4.5e-4               # m  (4.5% on 10 mm bar)
T_END    = 0.01                 # s
DT_TH    = 1.0e-4               # s → 100 TH frames
DT_ANIM  = 1.0e-3               # s

SEP = "#---1----|----2----|----3----|----4----|----5----|----6----|----7----|----8----|----9----|---10----|"


# ── format helpers ─────────────────────────────────────────────────────────────
def i10(v):  return f"{int(v):10d}"
def f20g(v): return f"{float(v):20.6g}"
def f20(v):  return f"{float(v):20.10e}"


def grnod_lines(ids):
    lines = []
    for i in range(0, len(ids), 8):
        lines.append("".join(i10(n) for n in ids[i:i+8]))
    return "\n".join(lines)


def nid(ix, iy, iz):
    return 1 + ix*(NY+1)*(NZ+1) + iy*(NZ+1) + iz


# ── mesh topology (same for every run) ───────────────────────────────────────
def _build_mesh():
    nodes = [
        (nid(ix, iy, iz), ix*(LX/NX), iy*(LY/NY), iz*(LZ/NZ))
        for ix in range(NX+1)
        for iy in range(NY+1)
        for iz in range(NZ+1)
    ]
    solid_elements = []
    eid = 1
    for ex in range(NX):
        for ey in range(NY):
            for ez in range(NZ):
                n = (
                    nid(ex,   ey,   ez), nid(ex+1, ey,   ez),
                    nid(ex+1, ey+1, ez), nid(ex,   ey+1, ez),
                    nid(ex,   ey,   ez+1), nid(ex+1, ey,   ez+1),
                    nid(ex+1, ey+1, ez+1), nid(ex,   ey+1, ez+1),
                )
                solid_elements.append((eid,) + n)
                eid += 1
    spring_elements = []
    for ix in range(NX+1):
        for iy in range(NY+1):
            seid = 129 + ix*(NY+1) + iy
            spring_elements.append((seid, nid(ix, iy, 0), nid(ix, iy, NZ)))

    bot_nodes   = sorted(nid(ix, iy,  0) for ix in range(NX+1) for iy in range(NY+1))
    top_nodes   = sorted(nid(ix, iy, NZ) for ix in range(NX+1) for iy in range(NY+1))
    top_monitor = nid(2, 2, NZ)   # node 117
    return nodes, solid_elements, spring_elements, bot_nodes, top_nodes, top_monitor


NODES, SOLID_ELEM, SPRING_ELEM, BOT_NODES, TOP_NODES, TOP_MONITOR = _build_mesh()
assert len(NODES) == 225 and len(SOLID_ELEM) == 128 and len(SPRING_ELEM) == 25


# ── fiber F(d) table ──────────────────────────────────────────────────────────
def make_fiber_fd(k1, k2, n_pos=40):
    d_neg = np.array([-2.0e-5, -1.0e-5, 0.0])
    d_pos = np.linspace(0.0, DISP_MAX * 1.05, n_pos)
    d_all = np.unique(np.concatenate([d_neg, d_pos]))
    F_all = np.zeros_like(d_all)
    for i, d in enumerate(d_all):
        if d > 0.0:
            lam  = 1.0 + d / LZ
            I4m1 = lam**2 - 1.0
            P    = 2.0 * k1 * lam * I4m1 * np.exp(k2 * I4m1**2)
            F_all[i] = A_BAR * P
    return list(zip(d_all, F_all))


def spr_dof_block(fid_a=0, hflag=0):
    card1 = f"{f20g(0.0)}{f20g(0.0)}{f20g(1.0)}{f20g(0.0)}{f20g(1.0)}"
    card2 = (f"{i10(fid_a)}{i10(hflag)}{i10(0)}{i10(0)}{i10(0)}"
             f"{'':10s}{f20g(-1.0e30)}{f20g(1.0e30)}")
    card3 = f"{f20g(0.0)}{f20g(0.0)}{f20g(0.0)}{f20g(0.0)}"
    return [card1, card2, card3]


# ── deck writers ──────────────────────────────────────────────────────────────
def write_starter(run_id, c, k1, k2, prefix, out_dir):
    MU1 = 2.0 * c
    fiber_fd = make_fiber_fd(k1, k2)
    s = []
    W = s.append

    W("#RADIOSS STARTER")
    W(SEP)
    W("/BEGIN")
    W(f"STAGE10E {run_id.upper()} HGO APPROX c={c/1e6:.4g}MPa k1={k1/1e6:.4g}MPa k2={k2:.4g} kappa=0")
    W("      2019         0")
    W(f"{'kg':>20}{'m':>20}{'s':>20}")
    W(f"{'kg':>20}{'m':>20}{'s':>20}")

    W(SEP)
    W("#  MATERIALS")
    W(SEP)

    W("/MAT/OGDEN/1")
    W(f"MATRIX LAW42 NEO-HOOKEAN c={c/1e6:.4g}MPa nu={NU} rho={RHO}")
    W(f"#{'RHO_I':>19}")
    W(f"{f20g(RHO)}")
    W(f"#{'Nu':>19}{'sigma_cut':>20}{'Jstrain':>10}{'FUN_BULK':>10}{'Fscale_bulk':>20}{'M':>10}{'I_form':>10}")
    W(f"{f20g(NU)}{f20g(0.0)}{i10(0)}{i10(0)}{f20g(0.0)}{i10(0)}{i10(0)}")
    W(f"#{'Mu_1':>19}{'Mu_2':>20}{'Mu_3':>20}{'Mu_4':>20}{'Mu_5':>20}")
    W(f"{f20g(MU1)}{f20g(0.0)}{f20g(0.0)}{f20g(0.0)}{f20g(0.0)}")
    W("")
    W(f"#{'alpha_1':>19}{'alpha_2':>20}{'alpha_3':>20}{'alpha_4':>20}{'alpha_5':>20}")
    W(f"{f20g(ALPHA1)}{f20g(0.0)}{f20g(0.0)}{f20g(0.0)}{f20g(0.0)}")
    W("")

    W(SEP)
    W("/MAT/ELAST/2")
    W("SPRING PART DUMMY ELAST (force computed from SPR_GENE property)")
    W(f"#{'Init. dens.':>19}{'Ref. dens.':>20}")
    W(f"{f20g(1.0)}{f20g(0.0)}")
    W(f"#{'E':>19}{'nu':>20}")
    W(f"{f20g(1.0)}{f20g(0.3)}")

    W(SEP)
    W("#  PROPERTIES")
    W(SEP)

    W("/PROP/SOLID/1")
    W("HEXA8 FULL INTEGRATION H8C 2x2x2")
    W(f"#{'Isolid':>9}{'Ismstr':>10}{'':>10}{'Icpre':>10}{'Itetra10':>10}{'Inpts':>10}{'Itetra4':>10}{'Iframe':>10}{'Dn':>20}")
    W(f"{17:10d}{0:10d}{'':10s}{0:10d}{0:10d}{0:10d}{0:10d}{0:10d}{0.1:20g}")
    W(f"#{'qa':>19}{'qb':>20}{'h':>20}{'Lambda':>20}{'Mu':>20}")
    W(f"{1.1:20g}{0.05:20g}{0.1:20g}{0.0:20g}{0.0:20g}")
    W(f"#{'deltaT_min':>19}{'Istrain':>10}{'Ihkt':>10}")
    W(f"{0.0:20g}{0:10d}{0:10d}")

    W(SEP)
    W("/PROP/SPR_GENE/2")
    W(f"HGO FIBER SPRING SPR_GENE TYPE8  FUN_A3=2 (Z-direction) k1={k1/1e6:.4g}MPa k2={k2:.4g}")
    W(f"#{'Mass':>19}{'Inertia':>20}{'skew_ID':>10}{'sens_ID':>10}{'Isflag':>10}{'Ifail':>10}{'Ifail2':>10}{'Iequil':>10}")
    W(f"{f20g(MASS_SPR)}{f20g(INERTIA_SPR)}{i10(0)}{i10(0)}{i10(0)}{i10(0)}{i10(0)}{i10(0)}")
    W("#  --- Tx (no spring) ---")
    for line in spr_dof_block(fid_a=0): W(line)
    W("#  --- Ty (no spring) ---")
    for line in spr_dof_block(fid_a=0): W(line)
    W("#  --- Tz FIBER FUN_A3=2 HFLAG=0 nonlinear-elastic ---")
    for line in spr_dof_block(fid_a=2, hflag=0): W(line)
    W("#  --- Rx (no spring) ---")
    for line in spr_dof_block(fid_a=0): W(line)
    W("#  --- Ry (no spring) ---")
    for line in spr_dof_block(fid_a=0): W(line)
    W("#  --- Rz (no spring) ---")
    for line in spr_dof_block(fid_a=0): W(line)
    W(f"#{'Israte':>9}{'Asrate':>20}")
    W(f"{i10(0)}{f20g(1.0e30)}")

    W(SEP)
    W("#  PARTS")
    W(SEP)
    W("/PART/1")
    W("SOLID MATRIX")
    W(f"{i10(1)}{i10(1)}{i10(0)}")
    W(SEP)
    W("/PART/2")
    W("FIBER SPRINGS")
    W(f"{i10(2)}{i10(2)}{i10(0)}")

    W(SEP)
    W("#  NODES")
    W(SEP)
    W("/NODE")
    W(f"#{'node_ID':>9}{'X':>20}{'Y':>20}{'Z':>20}")
    for (n, x, y, z) in NODES:
        W(f"{i10(n)}{f20(x)}{f20(y)}{f20(z)}")

    W(SEP)
    W("#  SOLID ELEMENTS (Part 1)")
    W(SEP)
    W("/BRICK/1")
    W(f"#{'Eid':>9}{'N1':>10}{'N2':>10}{'N3':>10}{'N4':>10}{'N5':>10}{'N6':>10}{'N7':>10}{'N8':>10}")
    for (e, n1, n2, n3, n4, n5, n6, n7, n8) in SOLID_ELEM:
        W(f"{i10(e)}{i10(n1)}{i10(n2)}{i10(n3)}{i10(n4)}{i10(n5)}{i10(n6)}{i10(n7)}{i10(n8)}")

    W(SEP)
    W("#  SPRING ELEMENTS (Part 2, fiber approximation)")
    W(SEP)
    W("/SPRING/2")
    W(f"#{'sprg_ID':>9}{'node_ID1':>10}{'node_ID2':>10}{'node_ID3':>10}{'node_ID4':>10}{'node_ID5':>10}{'node_ID6':>10}{'':>20}{'Skew_ID':>10}")
    for (se, n1, n2) in SPRING_ELEM:
        W(f"{i10(se)}{i10(n1)}{i10(n2)}{i10(0)}{i10(0)}{i10(0)}{i10(0)}{'':20s}{i10(0)}")

    W(SEP)
    W("#  BOUNDARY CONDITIONS")
    W(SEP)
    W("/BCS/1")
    W("BOTTOM FIXED TxTyTz")
    W("#  Tra rot   skew_ID  grnod_ID")
    W("   111 000         0         1")
    W("/GRNOD/NODE/1")
    W("BOTTOM FACE NODES")
    W(grnod_lines(BOT_NODES))

    W(SEP)
    W("/BCS/2")
    W("TOP LATERAL FIX TxTy")
    W("#  Tra rot   skew_ID  grnod_ID")
    W("   110 000         0         2")
    W("/GRNOD/NODE/2")
    W("TOP FACE NODES")
    W(grnod_lines(TOP_NODES))

    W(SEP)
    W("#  FUNCTIONS")
    W(SEP)
    W("/FUNCT/1")
    W("DISPLACEMENT RAMP")
    W(f"#{'X (time s)':>19}{'Y (disp m)':>20}")
    W(f"{f20g(0.0)}{f20g(0.0)}")
    W(f"{f20g(T_END)}{f20g(DISP_MAX)}")

    W(SEP)
    W("/FUNCT/2")
    W(f"HGO FIBER F(d) PER SPRING  d in m  F in N  k1={k1/1e6:.4g}MPa k2={k2:.4g}")
    W(f"#{'X (d, m)':>19}{'Y (F, N)':>20}")
    for (d, F) in fiber_fd:
        W(f"{f20g(d)}{f20g(F)}")

    W(SEP)
    W("#  IMPOSED DISPLACEMENT")
    W(SEP)
    W("/IMPDISP/1")
    W("IMPOSED Z DISPLACEMENT TOP")
    W(f"#{'Ifunct':>9}{'DIR':>10}{'Iskew':>10}{'Isensor':>10}{'Gnod_id':>10}{'Frame':>10}{'Icoor':>10}")
    W(f"{i10(1)}{'Z':>10}{i10(0)}{i10(0)}{i10(2)}{i10(0)}{i10(0)}")
    W(f"#{'Scale_x':>19}{'Scale_y':>20}{'Tstart':>20}{'Tstop':>20}")
    W(f"{f20g(1.0)}{f20g(1.0)}{f20g(0.0)}{f20g(T_END)}")

    W(SEP)
    W("#  TIME HISTORY OUTPUT")
    W(SEP)
    W("/TH/NODE/1")
    W("TOP CENTRE NODE DISPLACEMENT")
    W(f"#{'var1':>9}")
    W("DEF")
    W(f"#{'NODid':>9}{'Iskew':>10}")
    W(f"{i10(TOP_MONITOR)}{i10(0)}")

    W(SEP)
    W("/END")
    W(SEP)

    path = os.path.join(out_dir, f"{prefix}_0000.rad")
    with open(path, "w", newline="\n") as f:
        f.write("\n".join(s) + "\n")
    return path


def write_engine(run_num, prefix, out_dir):
    run_label = f"S10ER{run_num:02d}"
    e = []
    Ew = e.append

    Ew("#RADIOSS ENGINE")
    Ew(SEP)
    Ew("/DT")
    Ew(f"#{'safety_factor':>19}{'min_DT':>20}")
    Ew(f"{f20g(0.9)}{f20g(0.0)}")
    Ew(SEP)
    Ew("/ANIM/DT")
    Ew(f"#{'Tstart':>19}{'Tfreq':>20}")
    Ew(f"{f20g(0.0)}{f20g(DT_ANIM)}")
    Ew(SEP)
    Ew("/PRINT/-50/55")
    Ew(SEP)
    Ew("/PROC/1/0")
    Ew(SEP)
    Ew("/TFILE/4")
    Ew(f"#{'dT_HIS':>19}")
    Ew(f"{f20g(DT_TH)}")
    Ew(SEP)
    Ew(f"/RUN/{run_label}/1")
    Ew(f"{f20g(T_END)}")
    Ew(SEP)
    Ew("/VERS/2019")

    path = os.path.join(out_dir, f"{prefix}_0001.rad")
    with open(path, "w", newline="\n") as f:
        f.write("\n".join(e) + "\n")
    return path


def run_id_to_prefix(run_id):
    num = run_id.replace("run", "")
    return f"s10e_r{num}"


def generate_all_decks(models_root=MODELS_ROOT):
    os.makedirs(models_root, exist_ok=True)
    manifest = []
    for i, run in enumerate(RUNS, start=1):
        run_id = run["run_id"]
        prefix = run_id_to_prefix(run_id)
        out_dir = os.path.join(models_root, run_id)
        os.makedirs(out_dir, exist_ok=True)

        spath = write_starter(run_id, run["c"], run["k1"], run["k2"], prefix, out_dir)
        epath = write_engine(i, prefix, out_dir)

        fib_fd = make_fiber_fd(run["k1"], run["k2"])
        print(f"  {run_id}: c={run['c']/1e6:.4g} MPa  k1={run['k1']/1e6:.4g} MPa  "
              f"k2={run['k2']:.4g}  "
              f"F_max={fib_fd[-1][1]:.4f} N/spring  |  {run['notes']}")
        manifest.append({**run, "prefix": prefix, "out_dir": out_dir,
                         "starter": spath, "engine": epath})
    return manifest


if __name__ == "__main__":
    print("Generating Stage 10E decks ...")
    m = generate_all_decks()
    print(f"\nGenerated {len(m)} run pairs in {MODELS_ROOT}")
