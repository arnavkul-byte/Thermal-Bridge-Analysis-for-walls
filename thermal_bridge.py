import numpy as np
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.widgets import Slider, Button, RadioButtons
from matplotlib.patches import Rectangle
from matplotlib.colors import Normalize
from matplotlib import animation
import datetime, sys

plt.rcParams.update({
    'figure.facecolor':  '#0d0d1a',
    'axes.facecolor':    '#141428',
    'axes.edgecolor':    '#2e3456',
    'axes.labelcolor':   '#b0bec5',
    'axes.titlesize':    9,
    'axes.labelsize':    8,
    'text.color':        '#d0dce8',
    'xtick.color':       '#708090',
    'ytick.color':       '#708090',
    'xtick.labelsize':   7,
    'ytick.labelsize':   7,
    'legend.facecolor':  '#181830',
    'legend.edgecolor':  '#2e3456',
    'legend.fontsize':   7,
    'grid.color':        '#1e2040',
    'grid.alpha':        0.6,
    'font.size':         8,
})

class ThermalBridgeApp:
    NX, NY = 100, 80
    LY = 0.40                     # stud bay height (m)
    OMEGA = 1.5                   # SOR relaxation
    CONV = 1e-4                   # convergence threshold (K)
    MAX_ITER = 50_000
    RH = 35.0                     # indoor relative humidity (%)
    L_GYP   = 0.0127
    L_CAV   = 0.0889
    L_OSB   = 0.0111
    L_VIN   = 0.0095
    STUD_W  = 0.0413              
    FL_TH   = 0.0015              
    MAT = {
        'gypsum': (0.160,  784, 1090),
        'batt':   (0.040,   15,  840),
        'spray':  (0.026,   30, 1400),
        'mineral':(0.033,  100,  840),
        'steel':  (50.0,  7800,  502),
        'wood':   (0.12,   550, 2300),
        'osb':    (0.130,  600, 1700),
        'xps':    (0.029,   35, 1450),
        'vinyl':  (0.160, 1400,  900),
    }
    def __init__(self):
        self.T_in   = 21.0;   self.T_out  = -18.0
        self.h_in   = 8.3;    self.h_out  = 34.0
        self.xps_th = 0.0254
        self.ipf    = 100                     # iters per frame
        self.ins    = 'batt';  self.stud = 'steel'
        self.dmode  = 'Temperature'
        self.mode      = 'steady'
        self.it        = 0
        self.res       = 1.0
        self.conv      = False
        self.res_hist  = []
        self.t_sim     = 0.0
        self.dt        = 0.0
        self._build()
        self._fig()
        self._ctrl()
        self._cbar_mode = None
        self._draw_colorbar()

        self.anim = animation.FuncAnimation(
            self.fig, self._frame, interval=80,
            blit=False, cache_frame_data=False)
        plt.show()
    def _build(self):
        self.LX = self.L_GYP + self.L_CAV + self.L_OSB + max(self.xps_th, 0) + self.L_VIN
        if self.LX < 0.01:
            self.LX = 0.01
        self.dx = self.LX / (self.NX - 1)
        self.dy = self.LY / (self.NY - 1)
        self.xn = np.linspace(0, self.LX, self.NX)
        self.yn = np.linspace(0, self.LY, self.NY)
        self.XX, self.YY = np.meshgrid(self.xn, self.yn)
        self.xg = self.L_GYP
        self.xc = self.L_GYP + self.L_CAV
        self.xo = self.xc + self.L_OSB
        self.xx = self.xo + max(self.xps_th, 0)
        self.sy = self.LY / 2
        self.sy0 = self.sy - self.STUD_W / 2
        self.sy1 = self.sy + self.STUD_W / 2
        X, Y = self.XX, self.YY
        ki, ri, ci = self.MAT[self.ins]
        ks, rs, cs = self.MAT[self.stud]
        kg, rg, cg = self.MAT['gypsum']
        ko, ro, co = self.MAT['osb']
        kx, rx, cx = self.MAT['xps']
        kv, rv, cv = self.MAT['vinyl']
        self.k   = np.full((self.NY, self.NX), ki, dtype=np.float64)
        self.rcp = np.full((self.NY, self.NX), ri * ci, dtype=np.float64)
        m = X < self.xg
        self.k[m] = kg;  self.rcp[m] = rg * cg
        m = (X >= self.xc) & (X < self.xo)
        self.k[m] = ko;  self.rcp[m] = ro * co
        if self.xps_th > 0:
            m = (X >= self.xo) & (X < self.xx)
            self.k[m] = kx;  self.rcp[m] = rx * cx
        m = X >= self.xx
        self.k[m] = kv;  self.rcp[m] = rv * cv
        cav = (X >= self.xg) & (X < self.xc)
        sdy = (Y >= self.sy0) & (Y <= self.sy1)
        web_half = max(self.FL_TH, self.dy * 0.55)
        fl = cav & sdy & ((X < self.xg + self.FL_TH * 2) |
                           (X > self.xc - self.FL_TH * 2))
        wb = cav & sdy & (np.abs(Y - self.sy) < web_half)
        stud_mask = fl | wb
        self.k[stud_mask]   = ks
        self.rcp[stud_mask] = rs * cs
        eps = 1e-30
        self.ke = 2 * self.k[:, :-1] * self.k[:, 1:] / (self.k[:, :-1] + self.k[:, 1:] + eps)
        self.kn = 2 * self.k[:-1, :] * self.k[1:, :] / (self.k[:-1, :] + self.k[1:, :] + eps)
        ja = np.arange(1, self.NY - 1)
        ia = np.arange(1, self.NX - 1)
        JJ, II = np.meshgrid(ja, ia, indexing='ij')
        sel = (II + JJ) % 2 == 0
        self.rbj = [JJ[sel], JJ[~sel]]
        self.rbi = [II[sel], II[~sel]]
        if self.mode == 'transient':
            self.T = np.full((self.NY, self.NX), self.T_in, dtype=np.float64)
        else:
            self.T = np.outer(np.ones(self.NY),
                              np.linspace(self.T_in, self.T_out, self.NX)).copy()
        self._bc()
        self.qx = np.zeros_like(self.T)
        self.qy = np.zeros_like(self.T)
        self.qm = np.zeros_like(self.T)
    def _bc(self):
        kl = self.k[:, 0]
        self.T[:, 0] = (self.h_in * self.dx * self.T_in + kl * self.T[:, 1]) / \
                        (self.h_in * self.dx + kl)
        kr = self.k[:, -1]
        self.T[:, -1] = (self.h_out * self.dx * self.T_out + kr * self.T[:, -2]) / \
                         (self.h_out * self.dx + kr)
        self.T[0, :]  = self.T[1, :]
        self.T[-1, :] = self.T[-2, :]
    def _sor(self, n):
        idx2 = 1.0 / self.dx ** 2
        idy2 = 1.0 / self.dy ** 2
        for _ in range(n):
            if self.conv:
                return
            mr = 0.0
            for c in (0, 1):
                js, iss = self.rbj[c], self.rbi[c]
                ke = self.ke[js, iss]       # east
                kw = self.ke[js, iss - 1]   # west
                kn = self.kn[js, iss]       # north
                ks = self.kn[js - 1, iss]   # south
                num = (ke * self.T[js, iss + 1] + kw * self.T[js, iss - 1]) * idx2 + \
                      (kn * self.T[js + 1, iss] + ks * self.T[js - 1, iss]) * idy2
                den = (ke + kw) * idx2 + (kn + ks) * idy2
                den = np.maximum(den, 1e-30)
                tgs = num / den
                delta = self.OMEGA * (tgs - self.T[js, iss])
                self.T[js, iss] += delta
                mr = max(mr, np.max(np.abs(delta)))
            self._bc()
            self.it += 1
            self.res = mr
            if self.it % max(1, n // 8) == 0:
                self.res_hist.append((self.it, mr))
            if mr < self.CONV or self.it >= self.MAX_ITER:
                self.conv = True
                self.res_hist.append((self.it, mr))
                return
    def _transient(self, n):
        if self.dt == 0:
            self.dt = 0.9 * min(self.dx ** 2, self.dy ** 2) * \
                      np.min(self.rcp) / (4.0 * np.max(self.k))
        idx2 = 1.0 / self.dx ** 2
        idy2 = 1.0 / self.dy ** 2
        ke = self.ke[1:-1, 1:]
        kw = self.ke[1:-1, :-1]
        kn = self.kn[1:, 1:-1]
        ks = self.kn[:-1, 1:-1]
        rcp = self.rcp[1:-1, 1:-1]
        for _ in range(n):
            T = self.T
            div = (ke * (T[1:-1, 2:] - T[1:-1, 1:-1]) -
                   kw * (T[1:-1, 1:-1] - T[1:-1, :-2])) * idx2 + \
                  (kn * (T[2:, 1:-1] - T[1:-1, 1:-1]) -
                   ks * (T[1:-1, 1:-1] - T[:-2, 1:-1])) * idy2
            self.T[1:-1, 1:-1] += self.dt * div / rcp
            self._bc()
            self.t_sim += self.dt
            self.it += 1
    def _flux(self):
        T, k = self.T, self.k
        self.qx[:, 1:-1] = -k[:, 1:-1] * (T[:, 2:] - T[:, :-2]) / (2 * self.dx)
        self.qy[1:-1, :] = -k[1:-1, :] * (T[2:, :] - T[:-2, :]) / (2 * self.dy)
        self.qx[:, 0]  = -k[:, 0]  * (T[:, 1] - T[:, 0]) / self.dx
        self.qx[:, -1] = -k[:, -1] * (T[:, -1] - T[:, -2]) / self.dx
        self.qy[0, :]  = -k[0, :]  * (T[1, :] - T[0, :]) / self.dy
        self.qy[-1, :] = -k[-1, :] * (T[-1, :] - T[-2, :]) / self.dy
        self.qm = np.sqrt(self.qx ** 2 + self.qy ** 2)
    def _metrics(self):
        dT = self.T_in - self.T_out
        if abs(dT) < 1e-6:
            return {}
        Qtot = 0.0
        for j in range(self.NY):
            dy_ = self.dy if 0 < j < self.NY - 1 else self.dy / 2
            Qtot += self.h_in * (self.T_in - self.T[j, 0]) * dy_
        Qm2 = Qtot / self.LY
        U = Qm2 / dT
        R = 1.0 / U if U > 0 else 999.0
        Rip = R * 5.678
        ki = self.MAT[self.ins][0]
        ks = self.MAT[self.stud][0]
        ri_ = 1 / self.h_in;  ro_ = 1 / self.h_out
        rg = self.L_GYP / self.MAT['gypsum'][0]
        ro = self.L_OSB / self.MAT['osb'][0]
        rx = (self.xps_th / self.MAT['xps'][0]) if self.xps_th > 0 else 0
        rv = self.L_VIN / self.MAT['vinyl'][0]
        R_ins = ri_ + rg + self.L_CAV / ki + ro + rx + rv + ro_
        R_stu = ri_ + rg + self.L_CAV / ks + ro + rx + rv + ro_
        fs = self.STUD_W / self.LY
        Rp = 1.0 / (fs / R_stu + (1 - fs) / R_ins)
        k_eff = fs * ks + (1 - fs) * ki
        Rs = ri_ + rg + self.L_CAV / k_eff + ro + rx + rv + ro_
        pen = (Rp - R) / Rp * 100 if Rp > 0 else 0
        ix = np.unravel_index(np.argmax(self.qm), self.qm.shape)
        return dict(U=U, R=R, Rip=Rip, Rp=Rp, Rs=Rs,
                    Ri=R_ins, Rstu=R_stu, pen=pen,
                    Q=Qm2, qmx=self.qm[ix],
                    qx_=ix[1] * self.dx * 1e3, qy_=ix[0] * self.dy * 1e3,
                    fs=fs)
    def _dew(self):
        return self.T_in - (100 - self.RH) / 5.0
    def _fig(self):
        self.fig = plt.figure(figsize=(20, 11), num='2D Thermal Bridge Analysis')
        self.fig.text(0.44, 0.985, '2D  T H E R M A L   B R I D G E   A N A L Y S I S',
                      fontsize=13, fontweight='bold', color='#48c8e0',
                      ha='center', va='top', family='monospace')
        self.fig.text(0.44, 0.968, 'Composite Wall Cross-Section  ·  Finite Difference Method',
                      fontsize=8, color='#506878', ha='center', va='top')
        self.ax_f = self.fig.add_axes([0.17, 0.19, 0.365, 0.75])
        self.ax_cb = self.fig.add_axes([0.54, 0.19, 0.012, 0.75])
        self.ax_t = self.fig.add_axes([0.62, 0.765, 0.355, 0.18])
        self.ax_q = self.fig.add_axes([0.62, 0.555, 0.355, 0.165])
        self.ax_c = self.fig.add_axes([0.62, 0.375, 0.355, 0.13])
        self.ax_r = self.fig.add_axes([0.62, 0.19,  0.355, 0.13])
        self.m_ax, self.m_val, self.m_lbl = [], [], []
        names = ['U_eff','R_eff (SI)','R_eff (IP)','R_1D ref',
                 'Bridge %','Q_total','Max |q|']
        units = ['W/m²·K','m²·K/W','ft²·°F·h/BTU','m²·K/W',
                 '%','W/m²','W/m²']
        cw = 0.104
        for i in range(7):
            ax = self.fig.add_axes([0.17 + i * (cw + 0.007), 0.025, cw, 0.10])
            ax.set_facecolor('#10102a')
            ax.set_xticks([]); ax.set_yticks([])
            for sp in ax.spines.values():
                sp.set_color('#2a4a6a'); sp.set_linewidth(1.2)
            vt = ax.text(0.5, 0.65, '—', ha='center', va='center',
                         fontsize=14, fontweight='bold', color='#50d0f0',
                         family='monospace', transform=ax.transAxes)
            lt = ax.text(0.5, 0.18, f'{names[i]}\n{units[i]}',
                         ha='center', va='center', fontsize=6.5,
                         color='#5a7a90', transform=ax.transAxes)
            self.m_ax.append(ax)
            self.m_val.append(vt)
            self.m_lbl.append(lt)
        self.ptxt = self.ax_f.text(
            0.01, 0.99, '', transform=self.ax_f.transAxes, fontsize=6.5,
            family='monospace', color='#d0eeff', va='top',
            bbox=dict(boxstyle='round,pad=0.3', fc='#08081a', ec='#2a5a8a', alpha=0.9))
        self.fig.canvas.mpl_connect('motion_notify_event', self._mouse)
    def _ctrl(self):
        sc = '#121228'
        ac = '#40d0e8'
        yp = [0.92, 0.875, 0.83, 0.785, 0.74, 0.695]
        cfgs = [
            ('T indoor (°C)',       15, 25, self.T_in,  '%.1f'),
            ('T outdoor (°C)',     -30, 10, self.T_out, '%.0f'),
            ('h indoor (W/m²K)',     5, 15, self.h_in,  '%.1f'),
            ('h outdoor (W/m²K)',   10, 50, self.h_out, '%.0f'),
            ('XPS thickness (mm)',   0, 75, self.xps_th * 1e3, '%.1f'),
            ('Solver speed (it/fr)',10,500, self.ipf,   '%.0f'),
        ]
        self.sl = []
        for i, (lb, lo, hi, v0, fmt) in enumerate(cfgs):
            ax = self.fig.add_axes([0.02, yp[i], 0.115, 0.016])
            ax.set_facecolor(sc)
            s = Slider(ax, '', lo, hi, valinit=v0, valfmt=fmt,
                       color=ac, initcolor='none')
            s.valtext.set_fontsize(7.5); s.valtext.set_color('#c0e8ff')
            self.fig.text(0.02, yp[i] + 0.020, lb, fontsize=7,
                          color='#7898a8', fontweight='500')
            self.sl.append(s)
        self.sl[0].on_changed(lambda v: self._p('ti', v))
        self.sl[1].on_changed(lambda v: self._p('to', v))
        self.sl[2].on_changed(lambda v: self._p('hi', v))
        self.sl[3].on_changed(lambda v: self._p('ho', v))
        self.sl[4].on_changed(lambda v: self._p('xps', v))
        self.sl[5].on_changed(lambda v: self._p('spd', v))
        self.fig.text(0.02, 0.665, 'Insulation Type', fontsize=7,
                      color='#7898a8', fontweight='600')
        ax_ri = self.fig.add_axes([0.02, 0.565, 0.115, 0.09])
        ax_ri.set_facecolor(sc)
        self.r_ins = RadioButtons(ax_ri,
            ['Batt  (k=0.040)', 'Spray Foam (k=0.026)', 'Min Wool (k=0.033)'],
            active=0, activecolor=ac)
        for lb in self.r_ins.labels:
            lb.set_fontsize(6.8); lb.set_color('#a0c0d0')
        self.r_ins.on_clicked(self._ri)
        self.fig.text(0.02, 0.545, 'Stud Type', fontsize=7,
                      color='#7898a8', fontweight='600')
        ax_rs = self.fig.add_axes([0.02, 0.475, 0.115, 0.06])
        ax_rs.set_facecolor(sc)
        self.r_stu = RadioButtons(ax_rs,
            ['Steel  (k=50)', 'Wood  (k=0.12)'],
            active=0, activecolor=ac)
        for lb in self.r_stu.labels:
            lb.set_fontsize(6.8); lb.set_color('#a0c0d0')
        self.r_stu.on_clicked(self._rs)
        self.fig.text(0.02, 0.455, 'Display Mode', fontsize=7,
                      color='#7898a8', fontweight='600')
        ax_rd = self.fig.add_axes([0.02, 0.37, 0.115, 0.075])
        ax_rd.set_facecolor(sc)
        self.r_dsp = RadioButtons(ax_rd,
            ['Temperature', 'Heat Flux', 'Both'],
            active=0, activecolor=ac)
        for lb in self.r_dsp.labels:
            lb.set_fontsize(6.8); lb.set_color('#a0c0d0')
        self.r_dsp.on_clicked(self._rd)
        bc, hc = '#12203a', '#1a3858'
        ax1 = self.fig.add_axes([0.02, 0.31, 0.115, 0.032])
        self.b_tr = Button(ax1, '▶  Run Transient', color=bc, hovercolor=hc)
        self.b_tr.label.set_fontsize(7.5); self.b_tr.label.set_color('#50d0e0')
        self.b_tr.on_clicked(self._bt)
        ax2 = self.fig.add_axes([0.02, 0.27, 0.115, 0.032])
        self.b_re = Button(ax2, '↻  Reset Steady', color=bc, hovercolor=hc)
        self.b_re.label.set_fontsize(7.5); self.b_re.label.set_color('#50d0e0')
        self.b_re.on_clicked(self._br)
        ax3 = self.fig.add_axes([0.02, 0.23, 0.115, 0.032])
        self.b_ex = Button(ax3, '[=]  Export Report', color=bc, hovercolor=hc)
        self.b_ex.label.set_fontsize(7.5); self.b_ex.label.set_color('#50d0e0')
        self.b_ex.on_clicked(self._be)
    def _p(self, w, v):
        if   w == 'ti':  self.T_in  = v
        elif w == 'to':  self.T_out = v
        elif w == 'hi':  self.h_in  = v
        elif w == 'ho':  self.h_out = v
        elif w == 'xps': self.xps_th = v / 1e3
        elif w == 'spd': self.ipf = int(v); return
        self._reset()
    def _ri(self, lb):
        if 'Batt' in lb:   self.ins = 'batt'
        elif 'Spray' in lb: self.ins = 'spray'
        else:                self.ins = 'mineral'
        self._reset()
    def _rs(self, lb):
        self.stud = 'steel' if 'Steel' in lb else 'wood'
        self._reset()
    def _rd(self, lb):
        self.dmode = lb
    def _bt(self, _):
        self.mode = 'transient'
        self.it = 0; self.res = 1.0; self.conv = False
        self.res_hist = []; self.t_sim = 0.0; self.dt = 0.0
        self._build()
    def _br(self, _):
        self.mode = 'steady'
        self._reset()
    def _be(self, _):
        self._export()
    def _reset(self):
        self.mode = 'steady'
        self.it = 0; self.res = 1.0; self.conv = False
        self.res_hist = []; self.t_sim = 0.0; self.dt = 0.0
        self._build()
        self._draw_colorbar()
    def _mouse(self, ev):
        if ev.inaxes != self.ax_f or ev.xdata is None:
            self.ptxt.set_text(''); return
        xm, ym = ev.xdata, ev.ydata
        i = int(np.clip(xm / 1e3 / self.dx, 0, self.NX - 1))
        j = int(np.clip(ym / 1e3 / self.dy, 0, self.NY - 1))
        self.ptxt.set_text(
            f'x={xm:.1f} mm  y={ym:.1f} mm\n'
            f'T = {self.T[j, i]:.2f} °C\n'
            f'|q| = {self.qm[j, i]:.1f} W/m²')
    def _draw_colorbar(self):
        self.ax_cb.clear()
        if self.dmode == 'Heat Flux':
            mx = max(np.max(self.qm), 1)
            norm = Normalize(0, mx)
            sm = plt.cm.ScalarMappable(norm=norm, cmap='inferno')
            lbl = 'Heat Flux (W/m²)'
            self._cbar_mode = 'flux'
        else:
            norm = Normalize(self.T_out, self.T_in)
            sm = plt.cm.ScalarMappable(norm=norm, cmap='RdYlBu_r')
            lbl = 'Temperature (°C)'
            self._cbar_mode = 'temp'
        sm.set_array([])
        self.fig.colorbar(sm, cax=self.ax_cb)
        self.ax_cb.tick_params(labelsize=6.5, colors='#708090')
        self.ax_cb.set_ylabel(lbl, fontsize=7, color='#8098a8')
    def _draw_field(self):
        ax = self.ax_f;  ax.clear(); ax.set_facecolor('#141428')
        xm = self.xn * 1e3;  ym = self.yn * 1e3
        if self.dmode in ('Temperature', 'Both'):
            ax.pcolormesh(xm, ym, self.T, cmap='RdYlBu_r',
                          vmin=self.T_out, vmax=self.T_in,
                          shading='gouraud', rasterized=True)
            lo = int(np.ceil(self.T_out / 3) * 3)
            hi = int(np.floor(self.T_in / 3) * 3)
            lvls = np.arange(lo, hi + 1, 3)
            lvls = lvls[(lvls > self.T_out + 1) & (lvls < self.T_in - 1)]
            if len(lvls) > 1:
                try:
                    cs = ax.contour(xm, ym, self.T, levels=lvls,
                                    colors='white', linewidths=0.45,
                                    linestyles='dashed', alpha=0.35)
                    ax.clabel(cs, inline=True, fontsize=5.5,
                              fmt='%d°C', colors='white')
                except Exception:
                    pass
        elif self.dmode == 'Heat Flux':
            ax.pcolormesh(xm, ym, self.qm, cmap='inferno',
                          shading='gouraud', rasterized=True)
        if self.dmode == 'Both':
            sk = 6
            qxs = self.qx[::sk, ::sk]
            qys = self.qy[::sk, ::sk]
            qms = np.sqrt(qxs ** 2 + qys ** 2) + 1e-10
            Xq, Yq = np.meshgrid(xm[::sk], ym[::sk])
            ax.quiver(Xq, Yq, qxs / qms, qys / qms, qms,
                      cmap='cool', scale=28, alpha=0.65,
                      width=0.004, headwidth=3.5, headlength=4)
        bnds = [self.xg, self.xc, self.xo, self.xx]
        for bx in bnds:
            bxm = bx * 1e3
            if 0 < bxm < self.LX * 1e3:
                ax.axvline(bxm, color='#ffffff', lw=0.5,
                           ls='--', alpha=0.25)
        zones = [(self.L_GYP / 2, 'Gypsum'),
                 (self.xg + self.L_CAV / 2, 'Cavity'),
                 (self.xc + self.L_OSB / 2, 'OSB')]
        if self.xps_th > 0:
            zones.append((self.xo + self.xps_th / 2, 'XPS'))
        zones.append((self.xx + self.L_VIN / 2, 'Vinyl'))
        for xc, nm in zones:
            ax.text(xc * 1e3, self.LY * 1e3 + 5, nm, ha='center',
                    va='bottom', fontsize=5.5, color='#6888a0')
        ax.add_patch(Rectangle(
            (self.xg * 1e3, self.sy0 * 1e3),
            self.L_CAV * 1e3, self.STUD_W * 1e3,
            lw=1.2, ec='#a0c0d8', fc='none', alpha=0.65))
        slb = 'Steel Stud' if self.stud == 'steel' else 'Wood Stud'
        ax.text((self.xg + self.L_CAV / 2) * 1e3, self.sy1 * 1e3 + 4,
                slb, ha='center', fontsize=6, color='#a0c0d8',
                fontweight='bold')
        Td = self._dew()
        if np.any(self.T < Td):
            try:
                ax.contourf(xm, ym, self.T, levels=[-200, Td],
                            colors=['#ff5050'], alpha=0.15, hatches=['///'])
            except Exception:
                pass
        ax.set_xlabel('Wall Depth (mm)', fontsize=8, color='#8098a8')
        ax.set_ylabel('Height (mm)', fontsize=8, color='#8098a8')
        st = ('CONVERGED' if self.conv else 'SOLVING') if self.mode == 'steady' \
            else f'TRANSIENT  t={self.t_sim:.1f}s' if self.t_sim < 60 \
            else f'TRANSIENT  t={self.t_sim/60:.1f}min'
        ax.set_title(f'Iter {self.it}  |  Res {self.res:.2e}  |  {st}',
                     fontsize=8, color='#90b0c8', fontweight='600', pad=6)
        ax.grid(True, alpha=0.12)
        self.ptxt = ax.text(
            0.01, 0.99, '', transform=ax.transAxes, fontsize=6.5,
            family='monospace', color='#d0eeff', va='top',
            bbox=dict(boxstyle='round,pad=0.3', fc='#08081a',
                      ec='#2a5a8a', alpha=0.9))
    def _draw_charts(self):
        xm = self.xn * 1e3
        jsb = min(self.NY - 1, int(round(self.sy / self.dy)))
        jin = min(self.NY - 1, int(round(self.LY * 0.75 / self.dy)))
        ax = self.ax_t;  ax.clear(); ax.set_facecolor('#141428')
        ax.plot(xm, self.T[jsb, :], '-', color='#ff6b6b', lw=1.4, label='Stud path')
        ax.plot(xm, self.T[jin, :], '-', color='#4dabf7', lw=1.4, label='Insulation path')
        ki = self.MAT[self.ins][0]
        ri_ = 1 / self.h_in;  ro_ = 1 / self.h_out
        rg = self.L_GYP / self.MAT['gypsum'][0]
        rc = self.L_CAV / ki
        ros = self.L_OSB / self.MAT['osb'][0]
        rx = (self.xps_th / self.MAT['xps'][0]) if self.xps_th > 0 else 0
        rv = self.L_VIN / self.MAT['vinyl'][0]
        Rt = ri_ + rg + rc + ros + rx + rv + ro_
        q1 = (self.T_in - self.T_out) / Rt if Rt > 0 else 0
        T1d = np.empty(self.NX)
        for ii, x in enumerate(self.xn):
            tl = self.T_in - q1 * ri_
            if x < self.xg:
                tl -= q1 * x / self.MAT['gypsum'][0]
            else:
                tl -= q1 * rg
                if x < self.xc:
                    tl -= q1 * (x - self.xg) / ki
                else:
                    tl -= q1 * rc
                    if x < self.xo:
                        tl -= q1 * (x - self.xc) / self.MAT['osb'][0]
                    else:
                        tl -= q1 * ros
                        if x < self.xx and self.xps_th > 0:
                            tl -= q1 * (x - self.xo) / self.MAT['xps'][0]
                        else:
                            tl -= q1 * rx
                            tl -= q1 * (x - self.xx) / self.MAT['vinyl'][0]
            T1d[ii] = tl
        ax.plot(xm, T1d, '--', color='#868e96', lw=0.9, label='1D reference')
        Td = self._dew()
        ax.axhline(Td, color='#ffa94d', lw=0.7, ls='--', alpha=0.6)
        ax.text(xm[-1] - 3, Td + 0.8, f'Dew {Td:.0f}°C', fontsize=5.5,
                color='#ffa94d', ha='right')
        for bx in (self.xg, self.xc, self.xo, self.xx):
            bxm = bx * 1e3
            if 0 < bxm < self.LX * 1e3:
                ax.axvline(bxm, color='#2e4a6a', lw=0.4, ls=':')
        ax.set_xlabel('Wall depth (mm)', fontsize=7)
        ax.set_ylabel('Temperature (°C)', fontsize=7)
        ax.set_title('Temperature Profile  T(x)', fontsize=8,
                     color='#a0c0d8', fontweight='600')
        ax.legend(fontsize=6, loc='best')
        ax.grid(True, alpha=0.15)
        ax2 = self.ax_q;  ax2.clear(); ax2.set_facecolor('#141428')
        ax2.plot(xm, self.qm[jsb, :], '-', color='#ff6b6b', lw=1.4, label='Stud path')
        ax2.plot(xm, self.qm[jin, :], '-', color='#4dabf7', lw=1.4, label='Insulation path')
        ip = np.argmax(self.qm[jsb, :])
        qp = self.qm[jsb, ip]
        if qp > 10:
            ax2.annotate(f'{qp:.0f} W/m²', xy=(xm[ip], qp),
                         xytext=(xm[ip] + 12, qp * 0.82),
                         fontsize=6, color='#ff6b6b',
                         arrowprops=dict(arrowstyle='->', color='#ff6b6b', lw=0.7))
        ax2.set_xlabel('Wall depth (mm)', fontsize=7)
        ax2.set_ylabel('|q|  (W/m²)', fontsize=7)
        ax2.set_title('Heat Flux Profile  |q(x)|', fontsize=8,
                     color='#a0c0d8', fontweight='600')
        ax2.legend(fontsize=6, loc='best')
        ax2.grid(True, alpha=0.15)
        ax3 = self.ax_c;  ax3.clear(); ax3.set_facecolor('#141428')
        if self.res_hist:
            it_, rs_ = zip(*self.res_hist)
            ax3.semilogy(it_, rs_, '-', color='#40d0e8', lw=1.1)
        ax3.axhline(self.CONV, color='#69db7c', lw=0.7, ls='--', alpha=0.6,
                    label=f'Threshold {self.CONV:.0e}')
        ax3.set_xlabel('Iteration', fontsize=7)
        ax3.set_ylabel('Max Residual (K)', fontsize=7)
        ax3.set_title('Solver Convergence', fontsize=8,
                     color='#a0c0d8', fontweight='600')
        ax3.legend(fontsize=6, loc='upper right')
        ax3.grid(True, alpha=0.15)
        ax3.set_yscale('log')
        ax4 = self.ax_r;  ax4.clear(); ax4.set_facecolor('#141428')
        mt = self._metrics()
        if mt:
            vals = [mt.get('Rs', 0), mt.get('Rp', 0), mt.get('R', 0)]
            labs = ['1D Series', '1D Parallel', '2D FDM']
            cols = ['#868e96', '#4dabf7', '#ff6b6b']
            bars = ax4.barh(labs, vals, color=cols, height=0.55, edgecolor='none')
            for b, v in zip(bars, vals):
                ax4.text(v + 0.03, b.get_y() + b.get_height() / 2,
                         f'{v:.2f}  (R-{v * 5.678:.1f} IP)',
                         va='center', fontsize=6, color='#c0d0e0')
        ax4.set_xlabel('R-value (m²·K/W)', fontsize=7)
        ax4.set_title('R-Value Comparison', fontsize=8,
                     color='#a0c0d8', fontweight='600')
        ax4.grid(True, axis='x', alpha=0.15)
    def _draw_metrics(self):
        mt = self._metrics()
        if not mt:
            return
        vs = [f"{mt['U']:.3f}", f"{mt['R']:.3f}", f"{mt['Rip']:.2f}",
              f"{mt['Rp']:.3f}", f"{mt['pen']:.1f}",
              f"{mt['Q']:.1f}", f"{mt['qmx']:.0f}"]
        cc = ['#50d0f0'] * 7
        p = mt.get('pen', 0)
        if p > 30:   cc[4] = '#ff6b6b'
        elif p > 15: cc[4] = '#ffa94d'
        for i, (t, v, c) in enumerate(zip(self.m_val, vs, cc)):
            t.set_text(v); t.set_color(c)
    def _frame(self, fr):
        if self.mode == 'steady' and not self.conv:
            self._sor(self.ipf)
        elif self.mode == 'transient':
            self._transient(min(self.ipf, 200))
        self._flux()
        need = 'flux' if self.dmode == 'Heat Flux' else 'temp'
        if need != self._cbar_mode:
            self._draw_colorbar()
        self._draw_field()

        if fr % 3 == 0 or self.conv:
            self._draw_charts()
            self._draw_metrics()
        return []
    def _export(self):
        self._flux()
        m = self._metrics()
        now = datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')
        st = 'Converged' if self.conv else 'Not converged'
        ki = self.MAT[self.ins][0]
        ks = self.MAT[self.stud][0]
        print(f"""
╔══════════════════════════════════════════════════════════╗
║       THERMAL BRIDGE ANALYSIS — SIMULATION REPORT       ║
╚══════════════════════════════════════════════════════════╝
  Date / Time       : {now}
  Grid              : {self.NX} × {self.NY}  ({self.NX * self.NY} nodes)
  Δx = {self.dx * 1e3:.3f} mm,   Δy = {self.dy * 1e3:.3f} mm

  ─── WALL CONFIGURATION ───
    Indoor temp       : {self.T_in:.1f} °C
    Outdoor temp      : {self.T_out:.1f} °C
    h_indoor          : {self.h_in:.1f} W/m²·K
    h_outdoor         : {self.h_out:.1f} W/m²·K
    Insulation type   : {self.ins}  (k = {ki} W/m·K)
    XPS thickness     : {self.xps_th * 1e3:.1f} mm
    Stud type         : {self.stud}  (k = {ks} W/m·K)
    Total wall depth  : {self.LX * 1e3:.1f} mm

  ─── THERMAL PERFORMANCE ───
    Effective U-value : {m['U']:.4f} W/m²·K
    Effective R-value : {m['R']:.4f} m²·K/W   (R-{m['Rip']:.2f} IP)
    1D Parallel R     : {m['Rp']:.4f} m²·K/W   (R-{m['Rp'] * 5.678:.2f} IP)
    1D Series R       : {m['Rs']:.4f} m²·K/W   (R-{m['Rs'] * 5.678:.2f} IP)
    Bridge penalty    : {m['pen']:.1f} %
    Total heat flux   : {m['Q']:.2f} W/m²
    Peak local flux   : {m['qmx']:.1f} W/m²  at (x={m['qx_']:.0f} mm, y={m['qy_']:.0f} mm)
    Stud area frac.   : {m['fs'] * 100:.1f} %

  ─── CONVERGENCE ───
    Iterations        : {self.it}
    Final residual    : {self.res:.3e} K
    Status            : {st}
    SOR ω             : {self.OMEGA}
""")
if __name__ == '__main__':
    app = ThermalBridgeApp()
