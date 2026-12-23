"""Regenerate Module 04 figures and tables using the project source."""
from pathlib import Path
import csv
import sys

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from scipy.ndimage import gaussian_filter1d
from scipy.signal import max_len_seq

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "src"))
import package as pkg

OUT = HERE / "results"
BITS = max_len_seq(9)[0]
TD = 5e-3 / 1.5e8
RATES = (10, 20, 32, 40, 56, 64, 70)
NAMES = ("Ideal RDL", "Lossy RDL", "Package A", "Package B")


def channels(f, resistance=6.0):
    w = 2 * np.pi * f[1:]
    z = resistance + 1j * w * 0.3333e-9  # ohm/mm
    y = w * 0.1333e-12 * (0.01 + 1j)  # siemens/mm
    line = np.empty((len(f), 2, 2), complex)
    line[0] = [[1, 5 * resistance], [0, 1]]
    line[1:] = pkg.build_rdl_abcd(np.sqrt(z / y), 1e3 * np.sqrt(z * y), 5)
    s = {"Ideal RDL": np.exp(-2j * np.pi * f * TD),
         "Lossy RDL": pkg.abcd_to_s(line)[:, 1, 0]}
    for name, inductance in zip(NAMES[2:], (50, 100)):
        params = pkg.BumpPadParams(l_bump_ph=inductance)
        tx, rx = pkg.build_transition_abcd(*pkg.compute_bump_pad_properties(f, params))
        s[name] = pkg.abcd_to_s(tx @ line @ rx)[:, 1, 0]
    return s


def crossing_delay(v, threshold, t, dt, ui):
    high = v >= threshold
    i = np.flatnonzero(high[:-1] != high[1:])
    times = t[i] + dt * (threshold - v[i]) / (v[i+1] - v[i])
    return np.median(times - ui * np.rint((times - TD) / ui))


def simulate(rate, rise=25, sps=100, resistance=6.0, keep=False):
    ui = 1e-9 / rate
    dt = ui / sps
    n = len(BITS) * sps
    t = (np.arange(n) + 0.5) * dt
    f = np.fft.rfftfreq(n, dt)
    phase = np.linspace(-0.5, 1.5, 2 * sps + 1)
    positions = (np.arange(len(BITS))[:, None] + phase) * ui

    def spectrum(bits):
        ideal = 0.5 * np.repeat(bits, sps)
        incident = gaussian_filter1d(ideal, rise * 1e-12 / (2.563 * dt), mode="wrap")
        return np.fft.rfft(incident)

    sig = spectrum(BITS)
    pulse = spectrum(np.arange(len(BITS)) == 0)
    rows, eyes = {}, {}
    for name, h in channels(f, resistance).items():
        dc = 0.5 * h[0].real
        expected = 0.5 if name == "Ideal RDL" else 50 / (100 + 5 * resistance)
        np.testing.assert_allclose(dc, expected, rtol=0, atol=1e-12)
        threshold = dc / 2
        v = np.fft.irfft(sig * h, n=n)
        delay = crossing_delay(v, threshold, t, dt, ui)
        traces = np.interp(positions + delay, t, v, period=n * dt)
        upper = traces[BITS == 1].min(axis=0)
        lower = traces[BITS == 0].max(axis=0)
        eh = upper[sps] - lower[sps]
        clearance = np.minimum(upper - threshold, threshold - lower)
        if clearance[sps] <= 0:
            tl = tr = 0.5
            ew = 0.0
        else:
            left = np.flatnonzero(clearance[:sps] <= 0)[-1]
            right = sps + np.flatnonzero(clearance[sps:] <= 0)[0]
            tl = np.interp(0, clearance[[left, left+1]], phase[[left, left+1]])
            tr = np.interp(0, clearance[[right, right-1]], phase[[right, right-1]])
            ew = tr - tl
        # One isolated 1 in the same periodic window, sampled at the PRBS delay.
        samples = np.interp(positions[:, sps] + delay, t,
                            np.fft.irfft(pulse * h, n=n), period=n * dt)
        # Circular superposition of all bit responses must recover every center sample.
        reconstructed = np.fft.irfft(np.fft.rfft(BITS) * np.fft.rfft(samples), n=len(BITS))
        np.testing.assert_allclose(reconstructed, traces[:, sps], atol=1e-10, rtol=0)
        rows[name] = dict(rate_Gbps=rate, rise_ps=rise, samples_per_UI=sps, channel=name,
                          R_ohm_per_mm=resistance, dc_V=dc, delay_ps=delay * 1e12,
                          min_one_mV=1000 * upper[sps], max_zero_mV=1000 * lower[sps],
                          EH_mV=1000 * eh, EW_UI=ew, EW_ps=1e12 * ui * ew,
                          V_margin_mV=1000*clearance[sps], t_margin_ps=1e12*ui*min(.5-tl,tr-.5),
                          left_UI=tl, right_UI=tr, isolated_mV=1000 * samples[0], other_bits_mV=1000 * (eh - samples[0]),
                          next_sample_mV=1000 * samples[1])
        if keep:
            eyes[name] = (phase, traces, threshold)
    return rows, eyes


def save_rows(filename, rows):
    with (OUT / filename).open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def baseline():
    OUT.mkdir(exist_ok=True)
    sweep = [r for rate in RATES for r in simulate(rate)[0].values()]
    rise = [r for edge in (15, 20, 25) for r in simulate(64, edge, 200)[0].values()]
    control = [r for rate in (10, 20, 32, 40) for r in simulate(rate, resistance=0)[0].values()]
    save_rows("rate_sweep.csv", sweep)
    save_rows("rise_time_check.csv", rise)
    save_rows("resistance_check.csv", control)
    print("DC and pulse superposition checks passed.")



bits4 = BITS
rates4 = list(RATES)
edges4 = np.arange(25, 0, -1)
out4 = OUT


def channels4(f):
    h = channels(f)
    return h["Package A"], h["Package B"]


def eye4(v, ui, sps):
    # Times in ps. One common delay per waveform, no per-bit retiming.
    dt = ui / sps
    th = 0.5 * 50 / 130
    t = (np.arange(v.size) + 0.5) * dt
    i = np.flatnonzero(np.diff(v >= th))
    cross = t[i] + dt * (th - v[i]) / (v[i+1] - v[i])
    delay = np.median(cross - ui * np.rint((cross - 5/0.15) / ui))
    x = np.linspace(-0.5, 1.5, 2*sps + 1)
    pos = (np.arange(bits4.size)[:, None] + x) * ui + delay
    traces = np.interp(pos, t, v, period=bits4.size * ui)
    hi = traces[bits4 == 1].min(axis=0)
    lo = traces[bits4 == 0].max(axis=0)
    eh = 1000 * (hi[sps] - lo[sps])
    gap = np.minimum(hi - th, th - lo)
    if gap[sps] <= 0:
        return eh, 0.0
    a = np.flatnonzero(gap[:sps] <= 0)[-1]
    b = sps + np.flatnonzero(gap[sps:] <= 0)[0]
    left = np.interp(0, gap[[a, a+1]], x[[a, a+1]])
    right = np.interp(0, gap[[b, b-1]], x[[b, b-1]])
    return eh, (right - left) * ui

def sweep4(rate, rises, sps=200):
    ui = 1000 / rate
    dt = ui / sps
    ideal = 0.5 * np.repeat(bits4, sps)
    hs = channels4(np.fft.rfftfreq(ideal.size, dt * 1e-12))
    rows = []
    for tr in rises:
        inc = gaussian_filter1d(ideal, tr / (2.563 * dt), mode="wrap")
        spec = np.fft.rfft(inc)
        (ha, wa), (hb, wb) = [
            eye4(np.fft.irfft(spec * h, n=ideal.size), ui, sps) for h in hs
        ]
        rows.append([rate, tr, sps, ha, hb, hb-ha, wa, wb, wb-wa])
    return np.array(rows)

def write4(name, rows):
    with (out4 / name).open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow("rate_Gbps rise_ps samples_per_UI EH_A_mV EH_B_mV dEH_B_minus_A_mV EW_A_ps EW_B_ps dEW_B_minus_A_ps".split())
        writer.writerows(rows)


def experiment4():
    OUT.mkdir(exist_ok=True)
    r64 = sweep4(64, edges4)
    turns4 = np.flatnonzero(np.diff(r64[:, 5] > 0))
    fine4 = np.concatenate([np.linspace(edges4[i], edges4[i+1], 11) for i in turns4])
    check4 = sweep4(64, np.unique(np.r_[fine4, 14, 12, 10, 6])[::-1], 400)
    write4("exp4_refined.csv", check4)
    print("Rise (ps)    EH A (mV)    EH B (mV)    B - A (mV)    B - A (ps)")
    for _, tr, _, ha, hb, dh, wa, wb, dw in r64:
        print(f"{tr:8.0f} {ha:12.3f} {hb:12.3f} {dh:13.3f} {dw:13.4f}")
    print("Eye-height crossover intervals at 64 Gbps")
    for p, q in zip(check4, check4[1:]):
        if p[5] * q[5] < 0 and abs(p[1] - q[1]) < 0.11:
            print(f"{q[1]:.1f} to {p[1]:.1f} ps")

    blue4, red4, ink4 = "#007972", "#bd4c19", "#18374c"
    fig4, axes4 = plt.subplots(2, 1, figsize=(10, 6.1), sharex=True, layout="constrained")
    for ax, col, lab in zip(axes4, [5, 8], ["Eye height (mV)", "Eye width (ps)"]):
        d = r64[:, col]
        ax.axhline(0, color=ink4, lw=1)
        ax.plot(edges4, d, color=ink4, lw=1.7)
        ax.scatter(edges4, d, c=np.where(d > 0, blue4, red4), s=47, zorder=3)
        ax.set_ylabel(lab)
        ax.grid(alpha=.17)
        ax.spines[["top","right"]].set_visible(False)
    axes4[0].set_title("64 Gbps    /    Package B − Package A", weight="bold")
    axes4[1].set(xlabel="10–90% rise time (ps)     →     faster edges", xticks=edges4, xlim=(25.6,.4))
    fig4.savefig(out4 / "fig05_edge_sweep.png", dpi=180, bbox_inches="tight")
    plt.show()

    grid4 = np.stack([r64 if rate == 64 else sweep4(rate, edges4) for rate in rates4])
    assert grid4.shape == (7, 25, 9) and np.isfinite(grid4).all()
    write4("exp4_grid.csv", grid4.reshape(-1, 9))
    cmap4 = LinearSegmentedColormap.from_list("B_minus_A", [red4, "#fffdf8", blue4])
    fig4, axes4 = plt.subplots(2, 1, figsize=(11, 6.8), layout="constrained")
    for ax, col, label in zip(axes4, [5, 8], ["Eye height (mV)", "Eye width (ps)"]):
        data = grid4[:, :, col]
        lim = np.abs(data).max()
        im = ax.imshow(data, aspect="auto", cmap=cmap4, vmin=-lim, vmax=lim, interpolation="nearest")
        ax.set(yticks=np.arange(7), yticklabels=rates4, ylabel="Data rate (Gbps)",
               xticks=np.arange(25), xticklabels=edges4)
        ax.set_title(label, loc="left", weight="bold")
        fig4.colorbar(im, ax=ax, pad=.018)
    axes4[1].set_xlabel("10–90% rise time (ps)     →     faster edges")
    fig4.suptitle("Package B − Package A     /     orange favors A, teal favors B", weight="bold")
    fig4.savefig(out4 / "fig06_edge_map.png", dpi=180, bbox_inches="tight")
    plt.show()



INK, TEAL, ORANGE, BLUE = "#16364b", "#00796f", "#d1691c", "#3366b3"
COLORS = ["#687785", BLUE, ORANGE, TEAL]
STYLES = [":", "-", "--", "-."]


def export(fig, name):
    fig.savefig(OUT / name, dpi=165, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def traces_at(rate):
    dt = 1000 / rate / 100
    raw = np.repeat(BITS, 100).astype(float)
    t = (np.arange(raw.size) + 0.5) * dt
    source = gaussian_filter1d(raw, 25 / (2.563 * dt), mode="wrap")
    inc = source / 2
    spec = np.fft.rfft(inc)
    hs = channels(np.fft.rfftfreq(raw.size, dt * 1e-12))
    return t, raw, source, inc, {k: np.fft.irfft(h * spec, n=raw.size) for k,h in hs.items()}


def draw_eye(ax, eye, color=TEAL, mark=False):
    x, v, th = eye
    ax.plot(x, 1000*v.T, color=color, lw=0.85, alpha=0.085)
    ax.axhline(1000*th, color=INK, ls=":", lw=0.9)
    ax.axvline(0.5, color=INK, ls=":", lw=0.9)
    ax.set(xlim=(-0.5,1.5), ylim=(-32,535), xticks=[-.5,0,.5,1,1.5])
    if mark:
        ax.plot(0.5,1000*th,"o",color=INK,ms=4)


def make_figures():
    plt.rcParams.update({"axes.spines.top":False,"axes.spines.right":False,
        "axes.edgecolor":"#bdcbd3","axes.labelcolor":INK,"text.color":INK,
        "xtick.color":INK,"ytick.color":INK,"font.size":10})
    runs = {r:simulate(r,keep=True) for r in RATES}
    t, raw, src, inc, v = traces_at(10)
    fig,(ax,eye) = plt.subplots(1,2,figsize=(12,3.6),width_ratios=[1.45,1],layout="constrained")
    sel = (t>800)&(t<2200)
    ax.step((t[sel]-.5)/100,raw[sel],where="post",ls=":",color="#84939f",label="Ideal NRZ")
    for y,col,txt in [(src,BLUE,"Source"),(inc,ORANGE,"Incident"),(v[NAMES[0]],TEAL,"Receiver")]:
        ax.plot(t[sel]/100,y[sel],lw=1.9,color=col,label=txt)
    for i in range(8,22):
        ax.text(i+.5,1.08,str(BITS[i]),ha="center",weight="bold",color=INK)
    ax.set(xlim=(8,22),ylim=(-.08,1.32),ylabel="Voltage (V)",xlabel="Time (UI)",xticks=range(8,23,2))
    ax.grid(alpha=.17)
    ax.set_title("10 Gbps   /   100 ps per bit",weight="bold")
    ax.legend(ncol=4,fontsize=8.3,loc="upper center",frameon=False)
    draw_eye(eye,runs[10][1][NAMES[0]])
    eye.set_title("Receiver eye after delay alignment",weight="bold")
    eye.set(xlabel="Time (UI)",ylabel="Receiver voltage (mV)",yticks=[0,125,250,375,500])
    for p,q,c in [((0,250),(1,250),BLUE),((.5,0),(.5,500),ORANGE)]:
        eye.annotate("",xy=p,xytext=q,arrowprops=dict(arrowstyle="<->",lw=2,color=c))
    eye.text(.08,270,"100 ps",color=BLUE,weight="bold")
    eye.text(.55,381,"500 mV",color=ORANGE,weight="bold")
    eye.plot(.5,250,"o",color=INK,ms=5)
    export(fig,"fig01a_read_eye.png")

    fig,axs=plt.subplots(1,3,figsize=(11.7,3.25),sharey=True,layout="constrained")
    for ax,rate in zip(axs,(10,40,64)):
        row=runs[rate][0][NAMES[0]]
        draw_eye(ax,runs[rate][1][NAMES[0]])
        ax.plot([.5,.5],[row["min_one_mV"],row["max_zero_mV"]],"o-",lw=2,color=ORANGE,ms=4)
        ax.set_title(f"{rate} Gbps   /   {1000/rate:g} ps per UI\n{row['EH_mV']:.1f} mV    ·    {row['EW_UI']:.3f} UI",weight="bold")
        ax.set_xlabel("Time (UI)")
    axs[0].set_ylabel("Receiver voltage (mV)")
    export(fig,"fig01_ideal_eyes.png")

    t, raw, src, inc, v = traces_at(32)
    fig=plt.figure(figsize=(12,6.2),layout="constrained")
    gs=fig.add_gridspec(2,3,height_ratios=[.85,1])
    tx,rx,zoom=fig.add_subplot(gs[0,:]),fig.add_subplot(gs[1,:2]),fig.add_subplot(gs[1,2])
    take=(t>250)&(t<688)
    tx.step(t[take],raw[take],where="mid",ls=":",color="#8a99a2",label="Ideal NRZ")
    tx.plot(t[take],src[take],color=BLUE,lw=2,label="Source")
    tx.plot(t[take],inc[take],color=ORANGE,lw=2,label="Incident")
    for i in range(8,22):
        tx.text((i+.5)*31.25,1.10,str(BITS[i]),ha="center",weight="bold")
    tx.set(ylim=(-.06,1.25),ylabel="Voltage (V)",xlim=(250,687.5),xlabel="Time (ps)")
    tx.set_title("32 Gbps   /   One input for all four channels",loc="left",weight="bold")
    tx.legend(loc="center left",ncol=1,framealpha=.94,fontsize=9,bbox_to_anchor=(.095,.59))
    for name,col,ls in zip(NAMES,COLORS,STYLES):
        for ax in [rx,zoom]:
            ax.plot(t[take],1000*v[name][take],lw=2,color=col,ls=ls,label=name)
    rx.axvspan(434,448,color="#d2e2ec",alpha=.65)
    rx.set(xlim=(250,687.5),ylim=(-25,615),xlabel="Time (ps)",ylabel="Receiver voltage (mV)")
    rx.set_title("Received waveforms before alignment",loc="left",weight="bold")
    rx.legend(loc="upper center",ncol=4,frameon=False,fontsize=9)
    zoom.set(xlim=(434,448),ylim=(70,405),xlabel="Time (ps)",ylabel="Receiver voltage (mV)")
    zoom.set_title("Rising edge before alignment",loc="left",weight="bold")
    for ax in (tx,rx,zoom): ax.grid(alpha=.19)
    export(fig,"fig02a_waveforms.png")

    fig,axs=plt.subplots(1,4,figsize=(12,3.2),layout="constrained",sharey=True)
    for ax,n,col in zip(axs,NAMES,COLORS):
        draw_eye(ax,runs[32][1][n],col,True)
        row=runs[32][0][n]
        ax.set_title(f"{n}\n{row['EH_mV']:.1f} mV    ·    {row['EW_ps']:.2f} ps",weight="bold",fontsize=10)
        ax.set_xlabel("Time (UI)")
    axs[0].set_ylabel("Receiver voltage (mV)")
    export(fig,"fig02b_aligned_eyes.png")

    fig,axs=plt.subplots(7,4,figsize=(12,13.3),sharex=True,sharey=True,layout="constrained")
    for line,r in zip(axs,RATES):
        for ax,name in zip(line,NAMES):
            draw_eye(ax,runs[r][1][name],TEAL,True)
            if r==10:ax.set_title(name,weight="bold")
            if r==70:ax.set_xlabel("Time (UI)")
            if name==NAMES[0]:ax.set_ylabel(f"{r} Gbps\nVoltage (mV)")
    fig.suptitle("Receiver eyes   /   25 ps rise time",weight="bold")
    export(fig,"fig02_eye_grid.png")

    fig,axs=plt.subplots(2,2,figsize=(12,7),layout="constrained")
    for ax,key,title,unit,diff in zip(axs.flat,["EH_mV","EW_UI","EH_mV","EW_ps"],
        ["Eye height","Eye width","Eye height change","Eye width change"],["mV","UI","mV","ps"],[False,False,True,True]):
        for j,n in enumerate(NAMES):
            if diff and j<2:continue
            vals=[runs[r][0][n][key]-(runs[r][0][NAMES[1]][key] if diff else 0) for r in RATES]
            ax.plot(RATES,vals,marker=["o","s","^","D"][j],ms=[5,9,7,4][j],
                    color=COLORS[j],ls="--" if j==2 else "-",lw=1.9,label=n+(" − Lossy RDL" if diff else ""))
        if diff:ax.axhline(0,color=INK,ls=":",lw=1)
        ax.set(xticks=RATES,xlabel="Data rate (Gbps)",ylabel=unit)
        ax.set_title(title,weight="bold")
        ax.grid(alpha=.2)
        ax.legend(fontsize=9,loc="best",framealpha=.94)
    export(fig,"fig03_eye_metrics.png")

    rows={(int(row['rise_ps']),row['channel']):row for row in csv.DictReader(open(OUT/'rise_time_check.csv'))}
    deltas=np.array([[float(rows[r,'Package B'][k])-float(rows[r,'Package A'][k]) for k in ('isolated_mV','other_bits_mV','EH_mV')] for r in (15,20,25)])
    
    fig,axs=plt.subplots(1,3,figsize=(11.5,3.65),sharey=True,layout="constrained")
    for ax,r,vals in zip(axs,(15,20,25),deltas):
        ax.bar(range(3),vals,color=['#5373a2',ORANGE,TEAL],width=.64)
        ax.set_title(f'{r} ps rise time',fontsize=13,fontweight='bold',pad=8)
        ax.axhline(0,color=INK,lw=.9)
        ax.set_axisbelow(True)
        ax.yaxis.grid(color='#e5edf1')
        ax.set_xticks([0,1,2],['Isolated 1','Other bits','Net EH'])
        ax.set_ylim(-1,.58)
        for i,v in enumerate(vals):
            ax.text(i,v+(.045 if v>=0 else -.045),f'{v:+.3f}',ha='center',va='bottom' if v>=0 else 'top',fontweight='bold' if i==2 else 'normal')
    axs[0].set_ylabel('Package B − Package A (mV)')
    fig.suptitle('64 Gbps   /   What changes the eye height?',fontweight='bold',fontsize=15)
    export(fig,'fig04_rise_time.png')


if __name__ == "__main__":
    baseline()
    make_figures()
    experiment4()
