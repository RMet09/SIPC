#!/usr/bin/env python3
"""
Double inverted pendulum on a cart (DIPC): an interactive simulation twin.

The window
  * Pause / Play (space bar), speed 0.5x to 1.5x (the - and + keys).
  * DD DU UD UU buttons (keys 1-4): the controller runs the planned transition from
    wherever it is balancing to the one you clicked, so all 12 are one click away.
        DD  both links hanging         DU  link 1 hanging, link 2 up
        UD  link 1 up, link 2 hanging  UU  both links up
    (link 1 is the one on the cart, link 2 the one on the elbow)
  * Push (p): taps link 2, in a random direction and never quite the same strength.
  * Reset (r): ends this run and starts a new one, hanging and still swinging a little.
  * The graphs: red is the run in progress, blue is an earlier run you chose to overlay.
    Solid lines are link 1, dashed lines link 2. The close-up graph shows how far the rig
    is from where the controller wants it (the balance point, or the plan during a
    transition); that is where the micro-corrections show. The dotted line there is the
    cart, on the right axis in mm.
  * The toolbar's save button saves a picture of the window as it is now.

Runs (bottom left)
  * Every run, from the start or a Reset to the next Reset, goes into the list with all its
    data. The list lasts as long as the window: close it and this session's runs are gone,
  * unless you keep them. Select a run (click its name) and press "Keep across sessions":
    it is saved in the dipc_runs folder next to this script (a .csv of the data, which opens
    in any spreadsheet, and a .json with its name and conditions) and is back in the list
    the next time. Pressed on the run in progress, it keeps that run when it ends.
  * Rename: select a run, type in the Name box, press Enter.
  * Overlay: tick the box in front of a run (up to 4). The run in progress, and every run
    after it, is drawn in red over it, and a faded blue copy of the rig replays it alongside.
  * Delete (two clicks) takes a run off the list, and deletes its files if it was kept.

Why no two runs are alike (everything the controller does not know: see Reality)
  Every run draws a fresh random seed from the operating system, and with it
  * a real rig whose masses, lengths and inertias are up to 1 % off the model,
  * dry and viscous friction in both joints (joint A also carries the slip ring),
  * encoder zero errors (std 0.06 deg), on top of the 4096-count rounding,
  * vibration from the stepper and the table, drafts that slowly come and go, and now and
    then someone bumping the table,
  * where the links are when you let go of them: hanging, but still swinging a few degrees.
  Nothing is scripted and you never choose the path. (--seed repeats one run exactly.)

Why it never sits perfectly still
  With friction in the joints, an LQR-balanced double pendulum cannot settle exactly: a
  joint sticks, the links move as one, the controller pushes harder, the joint slips. So
  the rig balances with a small, irregular wobble that the controller keeps correcting, as a
  real one does: about 2-3 deg and 3 cm peak to peak at UU, about 1 deg and 1.5 cm at DU
  and UD, a few tenths of a degree at DD. Real joints also stick harder at rest than they
  rub in motion, and their friction varies around the turn, so no two wobbles repeat.
  The wobble grows with the friction, and the friction is what limits a real build: with
  --friction 2 everything still works; at --friction 3 UU wobbles about 5 deg and 5 cm and
  some moves fail; at 4 it gets unreliable. So keep joint A (bearings and slip ring) under
  about 0.5 mN m and the elbow under about 0.1 mN m, and measure them (milestone M2).

The controller (Part 5 of the guide), with two additions a real rig needs
  * Hold: an LQR at the equilibrium it is at (at DD a gentle one, limited to 5 m/s^2).
    At DU, UD and UU it adds a trim: integral action on the cart position (guide section
    16). A real rig never knows exactly where straight up is; without the trim the cart
    would balance a centimetre or two off-centre. The trim learns the offset in about 3 s.
  * Transition: each of the 12 moves follows a trajectory planned offline by direct
    collocation (minimum integral of u^2, within +-0.15 m, 0.8 m/s and 15 m/s^2), tracked
    by time-varying LQR (TVLQR) whose final gain equals the goal's LQR.
  * A transition starts once the rig has been calm for 0.25 s (calm meaning inside its
    normal wobble), at a moment when the cart is near the centre and not out towards the
    side the move swings to. Clicking earlier queues it. A wobblier rig (more friction)
    that never gets that calm gets a wider window after a few seconds of waiting.
  * Catch and fallback: if a balance is lost (V = e'Se > 1 or a link more than 34 deg off)
    or the tracking error grows too large, the cart brakes, the swing energy is pumped out,
    and it comes to rest at DD. A braking guard stops the cart before the software limit.

What else is simulated (as in the guide's digital twin)
  * 1 kHz controller with zero-order hold; physics integrated with RK4 at 2 kHz
  * 1 ms angle measurement delay, compensated by predicting with the model
  * 4096-count encoders: encoder A reads phi1, encoder B on the elbow reads phi2 - phi1
  * angle rates from a model-based estimator (no raw differencing)
  * cart state from the stepper's own commands (true while no steps are lost)
  * drive limits 15 m/s^2 and 1 m/s; software track limit +-0.20 m, end stops at +-0.25 m

Conventions (the same as the DIPC theory guide and single_pendulum_sim.py)
  * phi1, phi2 are ABSOLUTE angles from the UPWARD vertical, counter-clockwise positive.
    Upright = 0, hanging = pi: DD (pi, pi), DU (pi, 0), UD (0, pi), UU (0, 0).
  * State X = (x, phi1, phi2, x_dot, phi1_dot, phi2_dot). Input u = cart acceleration in
    m/s^2 (stepper in velocity mode).
  * Angles stay continuous; only ERRORS are wrapped into (-pi, pi].
  * The graphs show angles in [-90, 270) degrees so that both "up" (0) and "down" (180)
    sit in the middle of the plot.

Usage
  python double_pendulum_sim.py                  # the window
  python double_pendulum_sim.py --test           # all 12 transitions in 10 random rigs each
  python double_pendulum_sim.py --check          # model and controller self-checks
  python double_pendulum_sim.py --friction 2     # twice the joint friction
  python double_pendulum_sim.py --rig-error 0.02 # the real rig up to 2 % off the model
  python double_pendulum_sim.py --ideal          # the guide's original noise-free rig
  python double_pendulum_sim.py --replan         # re-plan the 12 transitions (CasADi)

The 12 planned trajectories are read from double_pendulum_plans.npz next to this script.
If you change the rig numbers below, the file no longer matches and the script re-plans
them (pip install casadi; it takes a few minutes, once).

Requires numpy, scipy, matplotlib (and casadi only for re-planning).
"""
from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import math
import os
import sys
import time
from collections import deque
from dataclasses import dataclass, replace
from pathlib import Path

import numpy as np
from scipy.linalg import expm, solve_continuous_are, solve_discrete_are

PI, TWO_PI = math.pi, 2 * math.pi
INF = float("inf")
PLAN_FILE = Path(__file__).with_name("double_pendulum_plans.npz")
RUNS_DIR = Path(__file__).with_name("dipc_runs")


# ======================================================================
# Parameters: edit these to match your rig (milestone M2 of the guide)
# ======================================================================

@dataclass
class Rig:
    """The example rig of the theory guide (MLDoublePendulum as drawn, June 2026)."""
    L1: float = 0.160     # joint A (cart) to joint B (elbow) [m]
    m1: float = 0.045     # mass that rotates with link 1 [kg]
    l1: float = 0.090     # joint A to link 1's centre of mass [m]
    J1: float = 2.0e-4    # link 1's inertia about its own centre of mass [kg m^2]
    m2: float = 0.050     # mass that rotates with link 2 [kg]
    l2: float = 0.090     # joint B to link 2's centre of mass [m]
    J2: float = 2.3e-4    # link 2's inertia about its own centre of mass [kg m^2]
    L2: float = 0.168     # joint B to the tip of link 2 [m] (drawing only)
    d1: float = 0.0       # viscous friction at joint A [N m s/rad]
    d2: float = 0.0       # viscous friction at joint B [N m s/rad]
    g: float = 9.81       # [m/s^2]

    def lumped(self):
        """a1, a2 (first moments) and b1, b2, b12 (inertias), as in the guide."""
        a1 = self.m1 * self.l1 + self.m2 * self.L1
        a2 = self.m2 * self.l2
        b1 = self.J1 + self.m1 * self.l1 ** 2 + self.m2 * self.L1 ** 2
        b2 = self.J2 + self.m2 * self.l2 ** 2
        b12 = self.m2 * self.L1 * self.l2
        return a1, a2, b1, b2, b12


@dataclass
class Drive:
    a_max: float = 15.0   # max cart acceleration [m/s^2]
    v_max: float = 1.0    # max cart speed [m/s]
    x_soft: float = 0.20  # software track limit, from the centre [m]
    x_end: float = 0.25   # hard end stop [m]: passing it is a crash


@dataclass
class Planning:
    x_max: float = 0.15   # planning limits: tighter than the hardware, so the
    v_max: float = 0.8    # tracking feedback has room to correct
    a_max: float = 15.0
    N: int = 120          # collocation intervals
    durations: tuple = (1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0)  # tried shortest first


@dataclass
class Loop:
    Ts: float = 1e-3          # control period [s] (1 kHz)
    substeps: int = 2         # RK4 physics steps per control period
    delay_steps: int = 1      # angle measurement delay [control periods]
    enc_counts: int = 4096    # counts per revolution, both encoders
    observer_hz: float = 25.0 # bandwidth of the angle/rate estimator [Hz]
    predict_delay: bool = True
    log_every: int = 5        # store a graph point every 5 ms


@dataclass
class Tuning:
    Q: tuple = (25.0, 25.0, 25.0, 0.1, 0.1, 0.1)  # LQR weights (guide, Part 4)
    R: float = 0.01
    Q_track: tuple | None = None  # TVLQR weights while following a plan (None: the same Q)
    Qz: float = 3.0              # weight on the integral of x: the cart-centring trim (guide §16)
    trim_angle: float = 0.05     # the trim only learns while both links are within 2.9 deg ...
    trim_x: float = 0.05         # ... and the cart is within 5 cm of the centre
    trim_max: float = 2.0        # and never adds more than this [m/s^2]
    hold_dd_accel: float = 5.0   # the hanging (DD) controller stays gentle [m/s^2]
    lost_V: float = 1.0          # give up balancing when V = e'Se exceeds this ...
    lost_angle: float = 0.6      # ... or a link is this far off [rad] (34 deg)
    catch_V: float = 0.1         # a hand-over below this counts as a clean catch
    track_abort: float = 0.6     # abort a transition if a link is this far off the plan [rad]
    settle_on: float = 0.15      # pump energy out above this (fraction of the DD->UU energy)
    settle_off: float = 0.06     # ... and hand back to the DD controller below this
    settle_gain: float = 100.0   # [m/s^2 per kg m rad/s] energy removal
    settle_energy_accel: float = 2.0  # cap on the energy-removal part [m/s^2]
    settle_fade_x: float = 0.15  # no outward energy-removal push beyond this [m]
    settle_accel: float = 5.0    # cap on the total [m/s^2]
    settle_cx: float = 10.0      # cart centring while settling [1/s^2]
    settle_cv: float = 6.0       # [1/s]
    settled_x: float = 0.015     # "settled" (ready for the next transition) when the cart
    settled_v: float = 0.08      # is within 1.5 cm and slower than 8 cm/s, both links are
    settled_angle: float = 0.03  # within 1.7 deg and slower than 0.35 rad/s, for 0.25 s on
    settled_rate: float = 0.35   # end. Wide enough for the normal wobble of a real rig (with
    settled_time: float = 0.25   # joint friction UU never sits still), tight enough to be safe.
    start_x: float = 0.01        # Then it starts the moment the cart is within 1 cm of the
    start_x_out: float = -0.002  # centre and at least 2 mm away from the side the move swings
    start_patience: float = 1.0  # to (after 1 s it drops the side rule, after 3 s the 1 cm rule).
    calm_widen: tuple = (2.0, 6.0)  # A rig that never gets that calm (more friction) widens the
                                    # calm window, from 1x after 2 s of waiting to 2x after 6 s
    push: float = 1.0            # the Push button adds up to this to phi2_dot [rad/s]


@dataclass
class Reality:
    """Everything that makes the simulated rig behave like a real one. The controller knows
    none of it. Every run draws its own values from these ranges with a fresh random seed,
    so no two runs are alike. Measure your rig (milestone M2) and narrow the ranges."""
    param_error: float = 0.01          # L1 m1 l1 J1 m2 l2 J2: each off the model by up to +-1 %
                                       # (at 2 % DD->UD starts to fail now and then: measure well)
    fric_A: tuple = (0.1e-3, 0.4e-3)   # dry friction at joint A [N m]: two bearings + the slip ring
    fric_B: tuple = (0.02e-3, 0.06e-3) # dry friction at joint B [N m]: two free-running bearings
    visc_A: tuple = (1.0e-5, 4.0e-5)   # viscous friction at joint A [N m s/rad]
    visc_B: tuple = (2.0e-6, 1.0e-5)   # viscous friction at joint B [N m s/rad]
    stick: float = 0.01                # dry friction builds up over this joint speed [rad/s]
    breakaway: tuple = (1.2, 1.8)      # a joint at rest needs this many times the running friction
    stribeck: float = 0.04             # ... and drops back to running friction by this speed [rad/s]
    ripple: tuple = (0.3, 0.6)         # friction varies by up to +-this fraction around each joint
    ripple_scale: tuple = (1.5, 12.0)  # ... in bumps this many degrees apart (bearings, slip ring)
    zero_error: float = 0.06           # encoder zero error, std per encoder [deg]
    vibration: tuple = (0.1, 0.35)     # stepper and table vibration felt by the links [m/s^2 per ms]
    draft: tuple = (0.006, 0.04)       # air currents and other small pushes, as a sideways
                                       # acceleration of the links (std) [m/s^2]
    draft_time: tuple = (0.4, 2.5)     # how slowly they change [s] ...
    gust_share: float = 0.5            # ... except this share, which differs between the links
    gust_time: tuple = (0.1, 0.3)      # and changes faster [s]
    bump_every: tuple = (15.0, 45.0)   # someone bumps the table, on average every ... [s]
    bump_size: tuple = (0.2e-3, 1.2e-3)  # how far the table jolts [m]
    bump_time: tuple = (0.03, 0.08)    # and over how long [s]
    start_swing: float = 3.0           # when a run starts the links still swing about this much [deg]
    start_rate: float = 0.15           # ... and this fast [rad/s]

    @classmethod
    def ideal(cls):
        """The guide's original twin: no friction, drafts, bumps or zero errors."""
        return cls(param_error=0.0, fric_A=(0.0, 0.0), fric_B=(0.0, 0.0), visc_A=(0.0, 0.0),
                   visc_B=(0.0, 0.0), ripple=(0.0, 0.0), zero_error=0.0, vibration=(0.2, 0.2),
                   draft=(0.0, 0.0), bump_every=(INF, INF), start_swing=0.0, start_rate=0.0)


EQ = {"DD": (PI, PI), "DU": (PI, 0.0), "UD": (0.0, PI), "UU": (0.0, 0.0)}
EQ_TEXT = {"DD": "both links hanging", "DU": "link 1 hanging, link 2 up",
           "UD": "link 1 up, link 2 hanging", "UU": "both links up"}
EQ_SHORT = {"DD": "both down", "DU": "1 down · 2 up", "UD": "1 up · 2 down", "UU": "both up"}

# The guide's table in section 24 (duration, effort, peak acceleration), for --check
GUIDE_TABLE = {"DD>UU": (2.5, 17.3, 5.8), "UU>DD": (2.5, 17.3, 5.8), "UU>DU": (1.5, 28.3, 11.3),
               "DU>UU": (1.5, 28.3, 11.3), "DU>UD": (1.0, 38.8, 14.2), "UD>DU": (1.0, 38.8, 14.2),
               "UU>UD": (3.0, 50.6, 12.2), "UD>UU": (3.0, 50.6, 12.2), "UD>DD": (2.0, 51.4, 10.7),
               "DD>UD": (2.0, 51.4, 10.7), "DU>DD": (1.0, 92.0, 15.0), "DD>DU": (1.0, 92.0, 15.0)}


def wrap(a: float) -> float:
    """Wrap an angle (error) into (-pi, pi]."""
    return (a + PI) % TWO_PI - PI


# ======================================================================
# Model (what the controller believes)
# ======================================================================
#   b1 phi1'' + b12 cos(D) phi2'' = a1 (g sin phi1 + u cos phi1) - b12 sin(D) phi2'^2 + friction
#   b12 cos(D) phi1'' + b2 phi2'' = a2 (g sin phi2 + u cos phi2) + b12 sin(D) phi1'^2 + friction
#   with D = phi1 - phi2 and x'' = u. The cart mass never appears: the input is
#   the cart's acceleration, which the stepper sets directly.

def make_accel(rig: Rig):
    """Returns accel(p1, p2, w1, w2, u) -> (phi1'', phi2''), plain Python for speed."""
    a1, a2, b1, b2, b12 = rig.lumped()
    g, d1, d2 = rig.g, rig.d1, rig.d2
    sin, cos = math.sin, math.cos

    def accel(p1, p2, w1, w2, u):
        D = p1 - p2
        cD, sD = cos(D), sin(D)
        wr = w2 - w1
        r1 = a1 * (g * sin(p1) + u * cos(p1)) - b12 * sD * w2 * w2 - d1 * w1 + d2 * wr
        r2 = a2 * (g * sin(p2) + u * cos(p2)) + b12 * sD * w1 * w1 - d2 * wr
        m = b12 * cD
        det = b1 * b2 - m * m
        return (b2 * r1 - m * r2) / det, (b1 * r2 - m * r1) / det

    return accel


def f_vec(X, u, rig: Rig):
    """Vectorised dynamics: X is (n, 6), u is (n,). Returns dX/dt as (n, 6)."""
    a1, a2, b1, b2, b12 = rig.lumped()
    g, d1, d2 = rig.g, rig.d1, rig.d2
    X = np.atleast_2d(X)
    u = np.broadcast_to(np.asarray(u, float), (len(X),))
    p1, p2, v, w1, w2 = X[:, 1], X[:, 2], X[:, 3], X[:, 4], X[:, 5]
    D = p1 - p2
    cD, sD = np.cos(D), np.sin(D)
    wr = w2 - w1
    r1 = a1 * (g * np.sin(p1) + u * np.cos(p1)) - b12 * sD * w2 ** 2 - d1 * w1 + d2 * wr
    r2 = a2 * (g * np.sin(p2) + u * np.cos(p2)) + b12 * sD * w1 ** 2 - d2 * wr
    m = b12 * cD
    det = b1 * b2 - m * m
    return np.column_stack([v, w1, w2, u, (b2 * r1 - m * r2) / det, (b1 * r2 - m * r1) / det])


def jacobians(X, u, rig: Rig, eps=1e-6):
    """A = df/dX and B = df/du by central differences, for many points at once."""
    X = np.atleast_2d(np.asarray(X, float))
    u = np.broadcast_to(np.asarray(u, float), (len(X),))
    A = np.empty((len(X), 6, 6))
    for j in range(6):
        dX = np.zeros(6)
        dX[j] = eps
        A[:, :, j] = (f_vec(X + dX, u, rig) - f_vec(X - dX, u, rig)) / (2 * eps)
    B = (f_vec(X, u + eps, rig) - f_vec(X, u - eps, rig)) / (2 * eps)
    return A, B


def rk4(s, a_cart, u_links, h, accel):
    """One RK4 step of the model. The cart moves with a_cart exactly; the links feel u_links."""
    x, p1, p2, v, w1, w2 = s
    k1a, k1b = accel(p1, p2, w1, w2, u_links)
    q1, q2, z1, z2 = p1 + 0.5 * h * w1, p2 + 0.5 * h * w2, w1 + 0.5 * h * k1a, w2 + 0.5 * h * k1b
    k2a, k2b = accel(q1, q2, z1, z2, u_links)
    r1, r2, y1, y2 = p1 + 0.5 * h * z1, p2 + 0.5 * h * z2, w1 + 0.5 * h * k2a, w2 + 0.5 * h * k2b
    k3a, k3b = accel(r1, r2, y1, y2, u_links)
    s1, s2, e1, e2 = p1 + h * y1, p2 + h * y2, w1 + h * k3a, w2 + h * k3b
    k4a, k4b = accel(s1, s2, e1, e2, u_links)
    h6 = h / 6
    return [x + v * h + 0.5 * a_cart * h * h,
            p1 + h6 * (w1 + 2 * z1 + 2 * y1 + e1),
            p2 + h6 * (w2 + 2 * z2 + 2 * y2 + e2),
            v + a_cart * h,
            w1 + h6 * (k1a + 2 * k2a + 2 * k3a + k4a),
            w2 + h6 * (k1b + 2 * k2b + 2 * k3b + k4b)]


def energy(p1, p2, w1, w2, rig: Rig):
    """Energy of the links in the cart's frame: 0 at UU at rest, -2g(a1 + a2) at DD at rest."""
    a1, a2, b1, b2, b12 = rig.lumped()
    return (0.5 * (b1 * w1 * w1 + 2 * b12 * math.cos(p1 - p2) * w1 * w2 + b2 * w2 * w2)
            + rig.g * (a1 * (math.cos(p1) - 1) + a2 * (math.cos(p2) - 1)))


def eq_state(name):
    p1, p2 = EQ[name]
    return np.array([0.0, p1, p2, 0.0, 0.0, 0.0])


# ======================================================================
# The real rig (what the simulation integrates; the controller never sees this)
# ======================================================================

def make_plant_accel(rig: Rig, visc_A=0.0, visc_B=0.0, stick=0.01, breakaway=1.0, stribeck=0.04):
    """Link accelerations of the real rig, with dry and viscous friction at both joints.
    A1 and A2 carry the sideways accelerations the links feel (the cart's, plus vibration,
    drafts and bumps), already multiplied by the right first moments; fA and fB are the
    running dry friction of the joints at their current angles (see Sim.step). Near rest the
    dry friction rises to `breakaway` times that (the Stribeck effect)."""
    a1, a2, b1, b2, b12 = rig.lumped()
    g = rig.g
    sin, cos, tanh, exp = math.sin, math.cos, math.tanh, math.exp
    inv, inv_s, extra = 1.0 / stick, 1.0 / stribeck, breakaway - 1.0

    def accel(p1, p2, w1, w2, A1, A2, fA, fB):
        D = p1 - p2
        cD, sD = cos(D), sin(D)
        wr = w2 - w1
        sA, sB = w1 * inv_s, wr * inv_s
        tA = -visc_A * w1 - fA * tanh(w1 * inv) * (1.0 + extra * exp(-sA * sA))   # joint A: cart on link 1
        tB = -visc_B * wr - fB * tanh(wr * inv) * (1.0 + extra * exp(-sB * sB))   # joint B: link 1 on link 2
        r1 = a1 * g * sin(p1) + A1 * cos(p1) - b12 * sD * w2 * w2 + tA - tB
        r2 = a2 * g * sin(p2) + A2 * cos(p2) + b12 * sD * w1 * w1 + tB
        m = b12 * cD
        det = b1 * b2 - m * m
        return (b2 * r1 - m * r2) / det, (b1 * r2 - m * r1) / det

    return accel


def rk4_plant(s, a_cart, A1, A2, fA, fB, h, accel):
    """One RK4 step of the real rig."""
    x, p1, p2, v, w1, w2 = s
    k1a, k1b = accel(p1, p2, w1, w2, A1, A2, fA, fB)
    q1, q2, z1, z2 = p1 + 0.5 * h * w1, p2 + 0.5 * h * w2, w1 + 0.5 * h * k1a, w2 + 0.5 * h * k1b
    k2a, k2b = accel(q1, q2, z1, z2, A1, A2, fA, fB)
    r1, r2, y1, y2 = p1 + 0.5 * h * z1, p2 + 0.5 * h * z2, w1 + 0.5 * h * k2a, w2 + 0.5 * h * k2b
    k3a, k3b = accel(r1, r2, y1, y2, A1, A2, fA, fB)
    s1, s2, e1, e2 = p1 + h * y1, p2 + h * y2, w1 + h * k3a, w2 + h * k3b
    k4a, k4b = accel(s1, s2, e1, e2, A1, A2, fA, fB)
    h6 = h / 6
    return [x + v * h + 0.5 * a_cart * h * h,
            p1 + h6 * (w1 + 2 * z1 + 2 * y1 + e1),
            p2 + h6 * (w2 + 2 * z2 + 2 * y2 + e2),
            v + a_cart * h,
            w1 + h6 * (k1a + 2 * k2a + 2 * k3a + k4a),
            w2 + h6 * (k1b + 2 * k2b + 2 * k3b + k4b)]


PARAM_NAMES = ("L1", "m1", "l1", "J1", "m2", "l2", "J2")


def new_seed() -> int:
    """A fresh seed from the operating system's randomness: nobody picks it."""
    return int(np.random.SeedSequence().entropy % (2 ** 31 - 1))


@dataclass
class World:
    """One draw of the real rig and its surroundings: what makes this run unlike any other."""
    seed: int
    plant: Rig
    param_err: dict
    fric_A: float
    fric_B: float
    visc_A: float
    visc_B: float
    stick: float
    breakaway: float
    stribeck: float
    ripple_A: tuple        # (amplitude, k1, phase1, k2, phase2): friction x (1 + a/2 (sin + sin))
    ripple_B: tuple
    zero_A: float
    zero_B: float
    vibration: float
    draft: float
    draft_time: float
    gust_share: float
    gust_time: float
    bump_every: float
    bump_size: tuple
    bump_time: tuple
    start: tuple

    def summary(self) -> str:
        bumps = "no bumps" if not math.isfinite(self.bump_every) else f"a bump every ~{self.bump_every:.0f} s"
        return (f"this run: friction {1e3 * self.fric_A:.1f} / {1e3 * self.fric_B:.2f} mN·m · "
                f"drafts {self.draft:.3f} m/s² · {bumps} · "
                f"encoder zeros {math.degrees(self.zero_A):+.2f}° / {math.degrees(self.zero_B):+.2f}°")

    def as_dict(self) -> dict:
        return {
            "seed": self.seed,
            "parameter_errors_percent": {k: round(100 * v, 3) for k, v in self.param_err.items()},
            "dry_friction_A_Nm": self.fric_A, "dry_friction_B_Nm": self.fric_B,
            "viscous_friction_A_Nms": self.visc_A, "viscous_friction_B_Nms": self.visc_B,
            "breakaway_ratio": self.breakaway, "friction_ripple_A": self.ripple_A[0],
            "friction_ripple_B": self.ripple_B[0],
            "encoder_zero_error_A_deg": math.degrees(self.zero_A),
            "encoder_zero_error_B_deg": math.degrees(self.zero_B),
            "vibration_m_s2": self.vibration, "draft_m_s2": self.draft, "draft_time_s": self.draft_time,
            "gust_time_s": self.gust_time,
            "mean_time_between_bumps_s": self.bump_every if math.isfinite(self.bump_every) else None,
            "start_offsets": [float(v) for v in self.start],
        }


def draw_world(re: Reality, model: Rig, seed: int, start_eq: str = "DD") -> World:
    """Draws this run's real rig, friction, encoder errors and weather from the seed."""
    rng = np.random.default_rng([seed, 1])

    def pick(rng_range, log=False):
        lo, hi = rng_range
        if not math.isfinite(lo):
            return INF
        if hi <= lo:
            return float(lo)
        if log and lo > 0:
            return float(math.exp(rng.uniform(math.log(lo), math.log(hi))))
        return float(rng.uniform(lo, hi))

    err = {k: float(rng.uniform(-re.param_error, re.param_error)) if re.param_error > 0 else 0.0
           for k in PARAM_NAMES}
    plant = replace(model, d1=0.0, d2=0.0, **{k: getattr(model, k) * (1 + e) for k, e in err.items()})
    fric_A, fric_B = pick(re.fric_A, log=True), pick(re.fric_B, log=True)
    visc_A, visc_B = pick(re.visc_A, log=True), pick(re.visc_B, log=True)
    breakaway = pick(re.breakaway)

    def ripple():
        a = pick(re.ripple)
        k1, k2 = (TWO_PI / math.radians(pick(re.ripple_scale, log=True)) for _ in range(2))
        return (a, k1, float(rng.uniform(0, TWO_PI)), k2, float(rng.uniform(0, TWO_PI)))
    ripple_A, ripple_B = ripple(), ripple()
    zr = math.radians(re.zero_error)
    zero_A = float(rng.normal(0.0, zr)) if zr > 0 else 0.0
    zero_B = float(rng.normal(0.0, zr)) if zr > 0 else 0.0
    vibration = pick(re.vibration)
    draft, draft_time = pick(re.draft, log=True), pick(re.draft_time, log=True)
    gust_time = pick(re.gust_time, log=True)
    bump_every = pick(re.bump_every, log=True)
    if re.start_swing > 0 and start_eq == "DD":
        sw, sr = math.radians(re.start_swing), re.start_rate
        start = (0.0, rng.normal(0, sw), rng.normal(0, 1.4 * sw), 0.0, rng.normal(0, sr), rng.normal(0, 1.4 * sr))
    elif re.start_swing > 0:
        start = (0.0, rng.normal(0, 0.003), rng.normal(0, 0.003), 0.0, rng.normal(0, 0.02), rng.normal(0, 0.02))
    else:
        start = (0.0, 0.004, -0.003, 0.0, 0.0, 0.0)      # the original twin's fixed start
    return World(seed, plant, err, fric_A, fric_B, visc_A, visc_B, re.stick, breakaway, re.stribeck,
                 ripple_A, ripple_B, zero_A, zero_B, vibration, draft, draft_time, re.gust_share,
                 gust_time, bump_every, tuple(re.bump_size), tuple(re.bump_time),
                 tuple(float(v) for v in start))


# ======================================================================
# LQR at the four equilibria
# ======================================================================

def c2d(A, B, Ts):
    """Exact zero-order-hold discretisation."""
    M = np.zeros((7, 7))
    M[:6, :6], M[:6, 6] = A, B
    E = expm(M * Ts)
    return E[:6, :6], E[:6, 6]


@dataclass
class LQR:
    K: np.ndarray   # (6,) discrete gain, u = -K e
    S: np.ndarray   # (6, 6) Riccati solution; V = e'Se is the catch test


def design_lqr(rig: Rig, loop: Loop, tune: Tuning):
    """Discrete LQR at 1 kHz with Q_d = Q Ts and R_d = R Ts (guide, section 14)."""
    Qd, Rd = np.diag(tune.Q) * loop.Ts, np.array([[tune.R * loop.Ts]])
    out = {}
    for name in EQ:
        A, B = jacobians(eq_state(name), 0.0, rig)
        Ad, Bd = c2d(A[0], B[0], loop.Ts)
        Bd = Bd.reshape(6, 1)
        S = solve_discrete_are(Ad, Bd, Qd, Rd)
        K = np.linalg.solve(Rd + Bd.T @ S @ Bd, Bd.T @ S @ Ad)[0]
        out[name] = LQR(K, S)
    return out


def trim_system(rig: Rig, name: str, Ts: float):
    """The linearised model at an equilibrium plus z = integral of x, discretised (7 states)."""
    A, B = jacobians(eq_state(name), 0.0, rig)
    M = np.zeros((8, 8))
    M[:6, :6] = A[0]
    M[6, 0] = 1.0
    M[:6, 7] = B[0]
    E = expm(M * Ts)
    return E[:7, :7], E[:7, 7:8]


def design_hold_gains(rig: Rig, loop: Loop, tune: Tuning):
    """Balance gains with a trim: integral action on the cart position (guide, section 16) at
    DU, UD and UU, u = -K e - kz z with z = the integral of x. A real rig never knows exactly
    where 'straight up' is (encoder zero errors, a centre of mass slightly off the link's
    axis). Without the trim the cart would balance a centimetre or two off-centre; with it,
    it learns the offset in about 3 s and drifts back to the middle."""
    Qd = np.diag((*tune.Q, tune.Qz)) * loop.Ts
    Rd = np.array([[tune.R * loop.Ts]])
    out = {}
    for name in ("DU", "UD", "UU"):
        Ad, Bd = trim_system(rig, name, loop.Ts)
        S = solve_discrete_are(Ad, Bd, Qd, Rd)
        K = np.linalg.solve(Rd + Bd.T @ S @ Bd, Bd.T @ S @ Ad)[0]
        out[name] = (K[:6].copy(), float(K[6]))
    return out


# ======================================================================
# Planning the 12 transitions (direct collocation, guide sections 20 and 24)
# ======================================================================

def plan_key(rig: Rig, pl: Planning) -> str:
    nums = [round(v, 12) for v in (*rig.lumped(), rig.d1, rig.d2, rig.g,
                                   pl.x_max, pl.v_max, pl.a_max, pl.N, *pl.durations)]
    return hashlib.sha1(json.dumps(nums).encode()).hexdigest()[:16]


def plan_transitions(rig: Rig, pl: Planning, log=print):
    """Plans all 12 transitions with CasADi + IPOPT, exactly as all_transitions.py in the
    guide: try both directions for each link that turns over, the shortest duration on the
    grid that solves, then the lowest effort (integral of u^2)."""
    try:
        import casadi as ca
    except ImportError:
        sys.exit("Planning the transitions needs CasADi:  pip install casadi")

    a1, a2, b1, b2, b12 = rig.lumped()
    g, d1, d2 = rig.g, rig.d1, rig.d2

    def f(X, u):
        p1, p2, w1, w2 = X[1], X[2], X[4], X[5]
        D = p1 - p2
        Mp = ca.vertcat(ca.horzcat(b1, b12 * ca.cos(D)), ca.horzcat(b12 * ca.cos(D), b2))
        rhs = ca.vertcat(a1 * ca.cos(p1) * u + a1 * g * ca.sin(p1) - b12 * ca.sin(D) * w2 ** 2
                         - d1 * w1 + d2 * (w2 - w1),
                         a2 * ca.cos(p2) * u + a2 * g * ca.sin(p2) + b12 * ca.sin(D) * w1 ** 2
                         - d2 * (w2 - w1))
        dw = ca.solve(Mp, rhs)
        return ca.vertcat(X[3], X[4], X[5], u, dw[0], dw[1])

    N = pl.N

    def solve(start, goal, T):
        opti = ca.Opti()
        X = opti.variable(6, N + 1)
        U = opti.variable(1, N + 1)
        h = T / N
        for k in range(N):
            opti.subject_to(X[:, k + 1] == X[:, k] + h / 2 * (f(X[:, k], U[k]) + f(X[:, k + 1], U[k + 1])))
        opti.minimize(h / 2 * ca.sum2(U[:, :-1] ** 2 + U[:, 1:] ** 2))
        opti.subject_to(X[:, 0] == start)
        opti.subject_to(X[:, N] == goal)
        opti.subject_to(opti.bounded(-pl.x_max, X[0, :], pl.x_max))
        opti.subject_to(opti.bounded(-pl.v_max, X[3, :], pl.v_max))
        opti.subject_to(opti.bounded(-pl.a_max, U, pl.a_max))
        s = np.linspace(0, 1, N + 1)
        opti.set_initial(X, np.outer(start, 1 - s) + np.outer(goal, s))
        opti.solver("ipopt", {"print_time": False},
                    {"print_level": 0, "max_iter": 1000, "sb": "yes"})
        try:
            sol = opti.solve()
        except RuntimeError:
            return None
        return np.array(sol.value(X)), np.array(sol.value(U)).ravel()

    plans = {}
    t_all = time.perf_counter()
    for a, b in itertools.permutations(EQ, 2):
        t0 = time.perf_counter()
        start = eq_state(a)
        turns = [[0.0] if a[i] == b[i] else [PI, -PI] for i in range(2)]
        best = None
        for d1_, d2_ in itertools.product(*turns):
            goal = start + np.array([0, d1_, d2_, 0, 0, 0])
            for T in pl.durations:
                res = solve(start, goal, T)
                if res is not None:
                    effort = float(np.sum((res[1][:-1] ** 2 + res[1][1:] ** 2) / 2) * T / N)
                    if best is None or (T, effort) < best[:2]:
                        best = (T, effort, d1_, d2_, *res)
                    break
        if best is None:
            sys.exit(f"No plan found for {a} -> {b}: try longer durations or looser limits.")
        T, effort, d1_, d2_, X, U = best
        plans[f"{a}>{b}"] = dict(T=T, X=X, U=U, turns=np.array([d1_, d2_]))
        log(f"  planned {a} -> {b}: link turns {math.degrees(d1_):+4.0f} {math.degrees(d2_):+4.0f} deg, "
            f"T = {T:.1f} s, effort {effort:5.1f}, peak {np.abs(U).max():4.1f} m/s^2  "
            f"({time.perf_counter() - t0:.0f} s)")
    log(f"  all 12 planned in {time.perf_counter() - t_all:.0f} s")
    return plans


def save_plans(plans, key, path=PLAN_FILE):
    data = {"key": np.array(key)}
    for k, p in plans.items():
        for field_name, val in p.items():
            data[f"{k}|{field_name}"] = np.asarray(val)
    np.savez_compressed(path, **data)


def load_plans(rig: Rig, pl: Planning, replan=False, log=print):
    key = plan_key(rig, pl)
    if not replan and PLAN_FILE.exists():
        d = np.load(PLAN_FILE)
        if str(d["key"]) == key:
            plans = {}
            for name in d.files:
                if "|" in name:
                    k, fld = name.split("|")
                    plans.setdefault(k, {})[fld] = d[name] if d[name].ndim else float(d[name])
            return plans
        log(f"{PLAN_FILE.name} was planned for different rig numbers: re-planning.")
    elif not replan:
        log(f"{PLAN_FILE.name} not found next to the script: planning the transitions.")
    log("Planning the 12 transitions with CasADi (a few minutes, done once)...")
    plans = plan_transitions(rig, pl, log)
    save_plans(plans, key)
    log(f"Saved {PLAN_FILE.name}")
    return plans


# ======================================================================
# Tracking a plan with time-varying LQR (guide section 21)
# ======================================================================

class Track:
    """One planned transition, resampled at the control rate, with its TVLQR gains."""

    def __init__(self, key, plan, rig: Rig, loop: Loop, tune: Tuning, S_goal):
        self.key = key
        self.start, self.goal = key.split(">")
        T, Xn, Un = float(plan["T"]), np.asarray(plan["X"]), np.asarray(plan["U"]).ravel()
        self.T, self.turns = T, np.asarray(plan["turns"])
        self.peak = float(np.abs(Un).max())
        Ts, N = loop.Ts, Un.size - 1
        h = T / N
        self.effort = float(np.sum((Un[:-1] ** 2 + Un[1:] ** 2) / 2) * h)
        n = int(round(T / Ts))
        t = np.arange(n + 1) * Ts
        k = np.minimum((t / h).astype(int), N - 1)
        s = (t / h - k)[:, None]
        F = f_vec(Xn.T, Un, rig)              # slopes at the knots, for cubic Hermite
        Xr = ((2 * s ** 3 - 3 * s ** 2 + 1) * Xn.T[k] + (s ** 3 - 2 * s ** 2 + s) * h * F[k]
              + (-2 * s ** 3 + 3 * s ** 2) * Xn.T[k + 1] + (s ** 3 - s ** 2) * h * F[k + 1])
        ur = (1 - s[:, 0]) * Un[k] + s[:, 0] * Un[k + 1]

        # linearise along the plan and discretise (series to 4th order, exact to ~1e-12 at 1 ms)
        A, B = jacobians(Xr, ur, rig)
        I = np.eye(6)
        A2 = A @ A
        A3 = A2 @ A
        Ad = I + A * Ts + A2 * Ts ** 2 / 2 + A3 * Ts ** 3 / 6 + A3 @ A * Ts ** 4 / 24
        Bd = np.einsum("nij,nj->ni", I * Ts + A * Ts ** 2 / 2 + A2 * Ts ** 3 / 6 + A3 * Ts ** 4 / 24, B)

        # backward Riccati recursion, starting from the goal's balance design
        Qd, Rd = np.diag(tune.Q_track or tune.Q) * Ts, tune.R * Ts
        S = S_goal.copy()
        K = np.zeros((n, 6))
        for i in range(n - 1, -1, -1):
            Ai, Bi = Ad[i], Bd[i]
            SB = S @ Bi
            Ki = (SB @ Ai) / (Rd + Bi @ SB)
            S = Qd + Ai.T @ S @ (Ai - np.outer(Bi, Ki))
            S = 0.5 * (S + S.T)
            K[i] = Ki
        self.n = n
        self.X = [tuple(r) for r in Xr]       # plain tuples: fast to index in the 1 kHz loop
        self.u = ur.tolist()
        self.K = [tuple(r) for r in K]
        self.peak_gain = float(np.abs(K[:, 1:3]).max())
        i = int(np.argmax(np.abs(Xr[:, 0])))
        self.side = 1.0 if Xr[i, 0] > 0 else -1.0   # the side of the track the cart swings out to


def build_tracks(plans, rig, loop, tune, lqr):
    return {k: Track(k, p, rig, loop, tune, lqr[k.split(">")[1]].S) for k, p in plans.items()}


# ======================================================================
# Controller: what would run on the microcontroller
# ======================================================================

MODES = ("hold", "move", "brake", "settle", "crash")


class Controller:
    def __init__(self, model: Rig, drive: Drive, loop: Loop, tune: Tuning, lqr, tracks, hold_gains,
                 start_eq="DD"):
        self.model, self.d, self.lp, self.tn = model, drive, loop, tune
        self.lqr, self.tracks = lqr, tracks
        # plain-float copies of the gains: much faster than numpy scalars in a 1 kHz loop
        self.K = {k: tuple(float(v) for v in L.K) for k, L in lqr.items()}
        self.S = {k: tuple(tuple(float(v) for v in row) for row in L.S) for k, L in lqr.items()}
        # balancing gains with the cart-centring trim, and the trim each balance point has
        # learned so far in this run (it is kept when the rig leaves and comes back)
        self.KI = {k: (tuple(float(v) for v in K6), float(kz)) for k, (K6, kz) in hold_gains.items()}
        self.z = {k: 0.0 for k in hold_gains}
        self.accel = make_accel(model)
        a1, a2, _, _, _ = model.lumped()
        self.a1, self.a2 = a1, a2
        self.E_span = 2 * model.g * (a1 + a2)       # energy between DD and UU at rest
        self.Ts = loop.Ts
        self.mode, self.eq = "hold", start_eq
        self.track, self.k, self.shift = None, 0, 0.0
        self.queued = None
        self.wait_from = None                       # since when a queued move has been waiting
        self.calm_since = None                      # since when the rig has looked settled
        self.events = []                            # (time, message)
        self.t = 0.0
        self.V = 0.0
        # cart: the stepper's own commands are the cart state
        self.x_cmd = 0.0
        self.v_cmd = 0.0
        # links: model-based estimator, both poles at z = exp(-w Ts)
        pz = math.exp(-2 * math.pi * loop.observer_hz * loop.Ts)
        self.alpha, self.beta = 1 - pz ** 2, (1 - pz) ** 2
        self.est = None
        self.u_hist = deque([0.0] * (loop.delay_steps + 1), maxlen=loop.delay_steps + 1)
        self.Xhat = (0.0, *EQ[start_eq], 0.0, 0.0, 0.0)

    # ---------- interface for the buttons ----------

    def note(self, msg):
        self.events.append((self.t, msg))

    def request(self, target):
        """A button asks for an equilibrium. Returns a short message for the window."""
        if self.mode == "crash":
            return "Crashed into the end stop: press Reset first"
        if self.mode == "move":
            return f"Busy with {self.track.start} → {self.track.goal}: wait for it to finish"
        if self.mode == "hold" and target == self.eq:
            self.queued = None
            return f"Already at {target}"
        if self.mode in ("brake", "settle") and target == "DD":
            self.queued = None
            return "Already on the way to DD"
        self.queued = target
        return f"→ {target} queued: starts as soon as the rig has settled"

    # ---------- estimator ----------

    def _estimate(self, y1, y2):
        Ts, acc = self.Ts, self.accel
        if self.est is None:
            self.est = [y1, y2, 0.0, 0.0]
        p1, p2, w1, w2 = self.est
        # predict one step with the command that was applied (the measurement is delay_steps old)
        d1, d2 = acc(p1, p2, w1, w2, self.u_hist[0])
        p1 += w1 * Ts + 0.5 * d1 * Ts * Ts
        p2 += w2 * Ts + 0.5 * d2 * Ts * Ts
        w1 += d1 * Ts
        w2 += d2 * Ts
        # correct with the encoders
        r1, r2 = y1 - p1, y2 - p2
        al, be = self.alpha, self.beta / Ts
        p1 += al * r1
        p2 += al * r2
        w1 += be * r1
        w2 += be * r2
        self.est = [p1, p2, w1, w2]
        # roll forward through the delay with the commands already sent
        if self.lp.predict_delay:
            for u in list(self.u_hist)[1:]:
                d1, d2 = acc(p1, p2, w1, w2, u)
                p1, p2 = p1 + w1 * Ts + 0.5 * d1 * Ts * Ts, p2 + w2 * Ts + 0.5 * d2 * Ts * Ts
                w1, w2 = w1 + d1 * Ts, w2 + d2 * Ts
        return p1, p2, w1, w2

    # ---------- helpers ----------

    def _error(self, X, eq):
        q1, q2 = EQ[eq]
        return (X[0], wrap(X[1] - q1), wrap(X[2] - q2), X[3], X[4], X[5])

    @staticmethod
    def _quad(S, e):
        v = 0.0
        for i in range(6):
            row = S[i]
            ei = e[i]
            for j in range(6):
                v += ei * row[j] * e[j]
        return v

    def _settled(self, e, k=1.0):
        tn = self.tn
        return (abs(e[0]) < k * tn.settled_x and abs(e[3]) < k * tn.settled_v
                and abs(e[1]) < k * tn.settled_angle and abs(e[2]) < k * tn.settled_angle
                and abs(e[4]) < k * tn.settled_rate and abs(e[5]) < k * tn.settled_rate)

    def _good_moment(self, calm_for, x, track):
        """Once the rig has been calm for settled_time, start when the cart is near the centre
        and not out towards the side this move swings to (that keeps the cart away from the
        track limit). If that moment does not come, be less fussy after 1 s and 3 s."""
        tn = self.tn
        if calm_for < tn.settled_time:
            return False
        wait = calm_for - tn.settled_time
        near = abs(x) < tn.start_x
        return ((near and x * track.side < tn.start_x_out) or (near and wait > tn.start_patience)
                or wait > 3 * tn.start_patience)

    def _energy_frac(self, X):
        E = energy(X[1], X[2], X[4], X[5], self.model)
        return (E + self.E_span) / self.E_span      # 0 at DD at rest, 1 at UU at rest

    def _set(self, mode, msg=None):
        self.mode = mode
        if msg:
            self.note(msg)

    def crash(self):
        self.mode, self.queued = "crash", None
        self.v_cmd = 0.0
        self.note("CRASH: the cart hit the end stop. Press Reset.")

    def trim(self):
        """The trim's current contribution at the balance point being held [m/s^2], or None."""
        if self.mode == "hold" and self.eq in self.z:
            return -self.KI[self.eq][1] * self.z[self.eq]
        return None

    # ---------- one control period ----------

    def update(self, t, y1, y2):
        """Encoder readings in, commanded cart acceleration out."""
        self.t = t
        Ts, d, tn = self.Ts, self.d, self.tn
        p1, p2, w1, w2 = self._estimate(y1, y2)
        x, v = self.x_cmd, self.v_cmd
        X = (x, p1, p2, v, w1, w2)
        self.Xhat = X
        if self.mode == "crash":
            self.u_hist.append(0.0)
            return 0.0

        # ----- supervisor: decide the mode -----
        if self.mode == "hold":
            e = self._error(X, self.eq)
            if self.eq == "DD":
                self.V = 0.0
                if self._energy_frac(X) > tn.settle_on:
                    self._set("settle", "Large swing: pumping the energy out")
            else:
                self.V = self._quad(self.S[self.eq], e)
                if self.V > tn.lost_V or max(abs(e[1]), abs(e[2])) > tn.lost_angle:
                    self.queued = None
                    self._set("brake", f"Lost the balance at {self.eq} (V = {self.V:.2f}): braking")
            if self.mode == "hold" and self.queued:
                if self.wait_from is None:
                    self.wait_from = t
                c0, c1 = tn.calm_widen
                widen = 1.0 + min(1.0, max(0.0, t - self.wait_from - c0) / (c1 - c0))
                if self.queued == self.eq:
                    self.queued = None
                elif not self._settled(e, widen):
                    self.calm_since = None
                elif self.calm_since is None:
                    self.calm_since = t
                elif self._good_moment(t - self.calm_since, x, self.tracks[f"{self.eq}>{self.queued}"]):
                    key = f"{self.eq}>{self.queued}"
                    self.track, self.k, self.shift = self.tracks[key], 0, x
                    self.queued = None
                    self._set("move", f"Starting {self.track.start} → {self.track.goal}: "
                                      f"{self.track.T:.1f} s plan, peak {self.track.peak:.1f} m/s²")
        elif self.mode == "move" and self.k >= self.track.n:
            goal = self.track.goal
            e = self._error(X, goal)
            self.V = self._quad(self.S[goal], e)
            self.eq = goal
            self._set("hold", f"Arrived at {goal}: V = {self.V:.4f} at the hand-over"
                              + (" (a clean catch)" if self.V < tn.catch_V else " (a rough catch)"))
        elif self.mode == "settle":
            e = self._error(X, "DD")
            if (self._energy_frac(X) < tn.settle_off and abs(e[1]) < 0.5 and abs(e[2]) < 0.5
                    and abs(x) < 0.08):
                self.eq = "DD"
                self._set("hold", "Settled: holding DD")
        elif self.mode == "brake" and v == 0.0:
            self._set("settle", "Cart stopped: pumping the swing energy out")

        if self.mode != "hold" or not self.queued:
            self.calm_since = self.wait_from = None

        # ----- braking guard: never run past the software track limit -----
        if self.mode in ("hold", "move", "settle") and x * v > 0 \
                and abs(x) + v * v / (2 * d.a_max) > d.x_soft:
            self.queued = None
            self._set("brake", "Braking guard: the cart would pass the track limit")

        # ----- control law for the mode -----
        mode = self.mode
        if mode == "hold":
            e = self._error(X, self.eq)
            if self.eq == "DD":
                K = self.K["DD"]
                a = -sum(K[i] * e[i] for i in range(6))
                a = max(-tn.hold_dd_accel, min(tn.hold_dd_accel, a))
            else:
                K, kz = self.KI[self.eq]
                z = self.z[self.eq]
                a = -sum(K[i] * e[i] for i in range(6)) - kz * z
                # the trim learns only while the balance is calm (no wind-up after a bump)
                if abs(e[1]) < tn.trim_angle and abs(e[2]) < tn.trim_angle and abs(x) < tn.trim_x:
                    zmax = tn.trim_max / abs(kz)
                    self.z[self.eq] = max(-zmax, min(zmax, z + x * Ts))
        elif mode == "move":
            tr, k = self.track, self.k
            Xr, K = tr.X[k], tr.K[k]
            e = (x - Xr[0] - self.shift, wrap(p1 - Xr[1]), wrap(p2 - Xr[2]),
                 v - Xr[3], w1 - Xr[4], w2 - Xr[5])
            if abs(e[1]) > tn.track_abort or abs(e[2]) > tn.track_abort:
                self._set("brake", f"{tr.start} → {tr.goal} failed: a link drifted "
                                   f"{math.degrees(max(abs(e[1]), abs(e[2]))):.0f}° off the plan. Braking")
                a = -v / Ts
            else:
                a = tr.u[k] - sum(K[i] * e[i] for i in range(6))
                self.k += 1
        elif mode == "settle":
            p = self.a1 * math.cos(p1) * w1 + self.a2 * math.cos(p2) * w2
            aE = -tn.settle_gain * p                       # dE/dt = u p, so this always removes energy
            aE = max(-tn.settle_energy_accel, min(tn.settle_energy_accel, aE))
            if aE * x > 0:                                 # ease off when it would push outward near the end
                aE *= max(0.0, 1.0 - abs(x) / tn.settle_fade_x)
            a = aE - tn.settle_cx * x - tn.settle_cv * v   # plus a slow pull back to the centre
            a = max(-tn.settle_accel, min(tn.settle_accel, a))
        else:  # brake
            a = -v / Ts

        # ----- drive limits: acceleration, then speed -----
        a = max(-d.a_max, min(d.a_max, a))
        v_new = max(-d.v_max, min(d.v_max, v + a * Ts))
        if self.mode == "brake" and abs(v_new) < 1e-12:
            v_new = 0.0
        a = (v_new - v) / Ts
        self.x_cmd = x + v * Ts + 0.5 * a * Ts * Ts
        self.v_cmd = v_new
        self.u_hist.append(a)
        return a

    def describe(self):
        """One line on what the controller is doing, for the window."""
        m = self.mode
        if m == "hold":
            if self.eq == "DD":
                s = f"Holding DD ({EQ_TEXT['DD']}): damping LQR"
            else:
                s = (f"Balancing at {self.eq} ({EQ_TEXT[self.eq]}) · V = {self.V:.3f} · "
                     f"trim {self.trim():+.2f} m/s²")
        elif m == "move":
            tr = self.track
            s = f"{tr.start} → {tr.goal}: following the plan (TVLQR), {self.k * self.Ts:.2f} of {tr.T:.2f} s"
        elif m == "brake":
            s = "Braking the cart"
        elif m == "settle":
            s = "Settling: pumping the swing energy out, then holding DD"
        else:
            s = "CRASHED into the end stop: press Reset"
        if self.queued:
            s += f" · queued → {self.queued}"
        return s


# ======================================================================
# Simulation: the "real" rig around the controller
# ======================================================================

LOG_KEYS = ("t", "x", "p1", "p2", "v", "a", "e1", "e2", "ex")


class Sim:
    """The real rig around the controller. Every run (new_run, or Reset in the window) draws
    a new World from a fresh random seed: a slightly different rig, different friction,
    different encoder zero errors, a different start, different drafts, vibration and bumps."""

    def __init__(self, model: Rig, drive: Drive, loop: Loop, tune: Tuning, reality: Reality,
                 lqr, tracks, hold_gains, seed=None):
        self.model, self.d, self.lp, self.tn, self.reality = model, drive, loop, tune, reality
        self.lqr, self.tracks, self.hold_gains = lqr, tracks, hold_gains
        self.q = TWO_PI / loop.enc_counts
        self.new_run(seed=seed)

    def new_run(self, start_eq="DD", seed=None):
        self.seed = new_seed() if seed is None else int(seed)
        w = self.world = draw_world(self.reality, self.model, self.seed, start_eq)
        self.rng = np.random.default_rng([self.seed, 2])
        self.accel = make_plant_accel(w.plant, w.visc_A, w.visc_B, w.stick, w.breakaway, w.stribeck)
        a1, a2, _, _, _ = w.plant.lumped()
        self.pa1, self.pa2 = a1, a2
        self.pm1l1, self.pm2L1 = w.plant.m1 * w.plant.l1, w.plant.m2 * w.plant.L1
        # drafts: slowly changing (Ornstein-Uhlenbeck) sideways accelerations, common to both
        # links, plus faster gusts that differ between them; started from their steady spread
        Ts = self.lp.Ts
        self.k_ou, self.k_gust = Ts / w.draft_time, Ts / w.gust_time
        sc, sg = w.draft * math.sqrt(1 - w.gust_share ** 2), w.draft * w.gust_share
        self.s_common = sc * math.sqrt(2 * Ts / w.draft_time)
        self.s_gust = sg * math.sqrt(2 * Ts / w.gust_time)
        self.dc, self.g1, self.g2 = (float(v) for v in self.rng.normal(0.0, 1.0, 3) * (sc, sg, sg))
        self.nbuf, self.ni = [], 0
        self.bump = None
        self.next_bump = (float(self.rng.exponential(w.bump_every)) if math.isfinite(w.bump_every)
                          else INF)
        self.t, self.k = 0.0, 0
        p1, p2 = EQ[start_eq]
        o = w.start
        self.s = [o[0], p1 + o[1], p2 + o[2], o[3], o[4], o[5]]
        self.ctrl = Controller(self.model, self.d, self.lp, self.tn, self.lqr, self.tracks,
                               self.hold_gains, start_eq)
        m = self._measure()
        self.buf = deque([m] * (self.lp.delay_steps + 1), maxlen=self.lp.delay_steps + 1)
        cap = 1 << 14
        self.log = {k: np.zeros(cap) for k in LOG_KEYS}
        self.log["mode"] = np.zeros(cap, dtype=np.int8)
        self.n_log = 0
        self.a = 0.0

    reset = new_run

    def _measure(self):
        """Encoder A reads phi1; encoder B on the elbow reads phi2 - phi1. Each has a small
        zero error, and both round to whole counts."""
        q, w = self.q, self.world
        m1 = math.floor((self.s[1] + w.zero_A) / q + 0.5) * q
        mrel = math.floor((self.s[2] - self.s[1] + w.zero_B) / q + 0.5) * q
        return m1, m1 + mrel

    @staticmethod
    def _ripple(r, angle):
        """Joint friction is not the same all the way round (bearing races, slip-ring tracks)."""
        a, k1, f1, k2, f2 = r
        return 1.0 + 0.5 * a * (math.sin(k1 * angle + f1) + math.sin(k2 * angle + f2))

    def _normals(self):
        if self.ni >= len(self.nbuf):
            self.nbuf = self.rng.standard_normal(4 * 4096).tolist()
            self.ni = 0
        i = self.ni
        self.ni = i + 4
        b = self.nbuf
        return b[i], b[i + 1], b[i + 2], b[i + 3]

    def _disturb(self):
        """Sideways accelerations felt by link 1 and link 2 during this control period:
        vibration (white), drafts (slowly changing) and, now and then, a bump of the table."""
        w = self.world
        n0, n1, n2, n3 = self._normals()
        k, kg = self.k_ou, self.k_gust
        self.dc += -k * self.dc + self.s_common * n1
        self.g1 += -kg * self.g1 + self.s_gust * n2
        self.g2 += -kg * self.g2 + self.s_gust * n3
        base = w.vibration * n0 + self.dc
        if self.t >= self.next_bump:
            size = float(self.rng.uniform(*w.bump_size)) * (1.0 if self.rng.random() < 0.5 else -1.0)
            dur = float(self.rng.uniform(*w.bump_time))
            self.bump = (self.t, size, dur)
            self.next_bump = self.t + dur + float(self.rng.exponential(w.bump_every))
            self.ctrl.note(f"Someone bumped the table: a {1000 * abs(size):.1f} mm jolt")
        if self.bump is not None:
            t0, size, dur = self.bump
            tau = self.t - t0
            if tau >= dur:
                self.bump = None
            else:   # the table moves by `size` along a half cosine and stops
                base += 0.5 * size * (PI / dur) ** 2 * math.cos(PI * tau / dur)
        return base + self.g1, base + self.g2

    def push(self):
        """Tap link 2 like a finger would: a random direction, never quite the same strength
        (70-100 % of Tuning.push; the full 1 rad/s is about the most UU and DU can take)."""
        dv = (1.0 if self.rng.random() < 0.5 else -1.0) * self.tn.push * float(self.rng.uniform(0.7, 1.0))
        self.s[5] += dv
        self.ctrl.note(f"Push: link 2 tapped ({dv:+.2f} rad/s)")

    def step(self):
        ctrl, lp = self.ctrl, self.lp
        self.buf.append(self._measure())
        y1, y2 = self.buf[0]
        a = ctrl.update(self.t, y1, y2)
        if ctrl.mode == "crash":
            a = 0.0
            self.s[3] = 0.0
            q1 = q2 = 0.0
        else:
            q1, q2 = self._disturb()
        A1 = self.pa1 * a + self.pm1l1 * q1 + self.pm2L1 * q2
        A2 = self.pa2 * (a + q2)
        s = self.s
        w = self.world
        fA = w.fric_A * self._ripple(w.ripple_A, s[1])          # dry friction at today's angles
        fB = w.fric_B * self._ripple(w.ripple_B, s[2] - s[1])
        h = lp.Ts / lp.substeps
        for _ in range(lp.substeps):
            s = rk4_plant(s, a, A1, A2, fA, fB, h, self.accel)
        if abs(s[0]) > self.d.x_end and ctrl.mode != "crash":
            s[0] = math.copysign(self.d.x_end, s[0])
            s[3] = 0.0
            ctrl.crash()
        self.s = s
        self.a = a
        self.t += lp.Ts
        self.k += 1
        if self.k % lp.log_every == 0:
            self._log()

    def reference(self):
        """Where the controller wants the rig right now: (x, phi1, phi2), or None."""
        c = self.ctrl
        if c.mode == "hold":
            return (0.0, *EQ[c.eq])
        if c.mode == "move":
            Xr = c.track.X[min(c.k, c.track.n - 1)]
            return (Xr[0] + c.shift, Xr[1], Xr[2])
        return None

    def _log(self):
        n = self.n_log
        if n == len(self.log["t"]):
            for key, arr in self.log.items():
                self.log[key] = np.concatenate([arr, np.zeros_like(arr)])
        L, s = self.log, self.s
        L["t"][n], L["x"][n], L["p1"][n], L["p2"][n] = self.t, s[0], s[1], s[2]
        L["v"][n], L["a"][n] = s[3], self.a
        ref = self.reference()
        if ref is None:
            L["e1"][n] = L["e2"][n] = L["ex"][n] = np.nan
        else:
            L["ex"][n], L["e1"][n], L["e2"][n] = s[0] - ref[0], wrap(s[1] - ref[1]), wrap(s[2] - ref[2])
        L["mode"][n] = MODES.index(self.ctrl.mode)
        self.n_log = n + 1

    def run(self, n_steps):
        for _ in range(n_steps):
            self.step()

    def request(self, target):
        return self.ctrl.request(target)

    def data(self):
        """A copy of this run's logged data (arrays), for the run history."""
        n = self.n_log
        return {k: v[:n].copy() for k, v in self.log.items()}


# ======================================================================
# Run history: this session's runs, plus the ones kept across sessions
# ======================================================================

RUN_COLUMNS = ("t", "x", "p1", "p2", "v", "a", "mode", "e1", "e2", "ex")
CSV_HEADER = ("t [s],x [m],phi1 [rad],phi2 [rad],x_dot [m/s],u [m/s^2],mode,"
              "phi1 error [rad],phi2 error [rad],x error [m]")
CSV_FORMAT = ("%.3f", "%.6f", "%.6f", "%.6f", "%.6f", "%.4f", "%d", "%.6f", "%.6f", "%.6f")


class Run:
    """One run-through: from the start (or a Reset) to the next Reset."""

    def __init__(self, num, name=None, created=None, seed=None):
        self.num = num
        self.name = name or f"Run {num}"
        self.created = time.time() if created is None else created
        self.seed = seed
        self.world = {}
        self.summary = ""
        self.data = None          # dict of arrays (None while running, or not loaded yet)
        self.duration = 0.0
        self.events = []
        self.kept = False         # saved across sessions (in the dipc_runs folder)
        self.keep_when_done = False
        self.stem = None          # file name without extension, once saved

    def file_stem(self):
        return f"run_{time.strftime('%Y%m%d_%H%M%S', time.localtime(self.created))}_{self.num}"


class RunStore:
    """This session's runs live in memory and are gone when the window closes, unless you
    keep them: then they are written to the dipc_runs folder next to this script (a .csv of
    the data you can open in any spreadsheet, plus a .json with the name and the run's
    conditions) and come back the next time you open the simulation."""

    def __init__(self, folder=RUNS_DIR, log=print):
        self.folder = Path(folder)
        self.log = log
        self.runs = []            # finished runs, newest first
        self._load_index()

    def _load_index(self):
        if not self.folder.is_dir():
            return
        for p in self.folder.glob("run_*.json"):
            try:
                meta = json.loads(p.read_text(encoding="utf-8"))
                r = Run(int(meta["num"]), meta.get("name"), float(meta["created_ts"]), meta.get("seed"))
                r.duration = float(meta.get("duration_s", 0.0))
                r.world = meta.get("world", {})
                r.summary = meta.get("summary", "")
                r.events = [tuple(e) for e in meta.get("events", [])]
                r.kept, r.stem = True, p.stem
                if p.with_suffix(".csv").exists():
                    self.runs.append(r)
            except Exception as exc:      # a damaged file should never stop the window opening
                self.log(f"Skipped {p.name}: {exc}")
        self.runs.sort(key=lambda r: r.created, reverse=True)

    def next_num(self, current=None):
        nums = [r.num for r in self.runs] + ([current.num] if current else [])
        return max(nums, default=0) + 1

    def add(self, run: Run):
        """A finished run joins the list; saved too if it was marked to be kept."""
        self.runs.insert(0, run)
        self.runs.sort(key=lambda r: r.created, reverse=True)
        return self.save(run) if run.keep_when_done else None

    def load(self, run: Run):
        """The run's data, read from disk the first time it is needed."""
        if run.data is None and run.kept and run.stem:
            arr = np.loadtxt(self.folder / f"{run.stem}.csv", delimiter=",", skiprows=1, ndmin=2)
            run.data = {k: arr[:, i].astype(np.int8 if k == "mode" else float)
                        for i, k in enumerate(RUN_COLUMNS)}
        return run.data

    def _meta(self, run: Run):
        return {"format": "dipc-run 1", "name": run.name, "num": run.num,
                "created": time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(run.created)),
                "created_ts": run.created, "seed": run.seed, "duration_s": round(run.duration, 3),
                "summary": run.summary, "world": run.world,
                "events": [[round(t, 3), m] for t, m in run.events],
                "columns": CSV_HEADER.split(","), "modes": list(MODES)}

    def _write_json(self, run: Run):
        path = self.folder / f"{run.stem}.json"
        tmp = path.with_suffix(".json.tmp")
        tmp.write_text(json.dumps(self._meta(run), indent=1, ensure_ascii=False), encoding="utf-8")
        os.replace(tmp, path)

    def save(self, run: Run):
        """Keep a finished run across sessions. Returns a message for the window."""
        if run.data is None:
            return f"{run.name} has no data to save"
        try:
            self.folder.mkdir(exist_ok=True)
            run.stem = run.stem or run.file_stem()
            d = run.data
            arr = np.column_stack([d[k] for k in RUN_COLUMNS])
            path = self.folder / f"{run.stem}.csv"
            tmp = path.with_suffix(".csv.tmp")
            np.savetxt(tmp, arr, delimiter=",", fmt=CSV_FORMAT, header=CSV_HEADER, comments="")
            os.replace(tmp, path)
            self._write_json(run)
        except OSError as exc:
            run.stem = None
            return f"Could not save {run.name}: {exc}"
        run.kept = True
        return f"{run.name} kept: saved in {self.folder.name}/{run.stem}.csv"

    def unsave(self, run: Run):
        """Stop keeping a run: delete its files. It stays in this session's list."""
        try:
            self.load(run)                # keep its data for the rest of this session
        except Exception:
            pass                          # an unreadable file is deleted all the same
        for ext in (".csv", ".json"):
            try:
                (self.folder / f"{run.stem}{ext}").unlink()
            except FileNotFoundError:
                pass
            except OSError as exc:
                return f"Could not remove {run.stem}{ext}: {exc}"
        run.kept, run.stem = False, None
        return f"{run.name} is no longer kept: it will be gone when you close the window"

    def rename(self, run: Run, name: str):
        run.name = name
        if run.kept and run.stem:
            try:
                self._write_json(run)
            except OSError as exc:
                return f"Renamed here, but could not update {run.stem}.json: {exc}"
        return f"Renamed to “{name}”"

    def delete(self, run: Run):
        msg = f"Deleted {run.name}"
        if run.kept:
            msg = self.unsave(run)
            if msg.startswith("Could not"):
                return msg
            msg = f"Deleted {run.name} and its saved files"
        self.runs.remove(run)
        return msg


# ======================================================================
# Interactive window
# ======================================================================

BG, PANEL = "#fcfcfb", "#ecebe6"
INK, INK2, GRID, RULE = "#0b0b0b", "#52514e", "#e4e3df", "#b8b7b1"
NOW, NOW_DARK = "#d62a1e", "#a3160e"          # this run: red
OVER = ("#1f66d1", "#5b9be8", "#0e3d8a", "#86b9f2")   # overlaid earlier runs: blues
OVER_ALPHA = 0.45
CART, KEPT = "#3d3c39", "#16865c"
MODE_COLOR = {"hold": "#1baf7a", "move": "#8a5cf6", "brake": "#e08a00", "settle": "#9a9994",
              "crash": "#0b0b0b"}
MODE_LABEL = {"hold": "balancing / holding", "move": "transition (TVLQR)", "brake": "braking",
              "settle": "settling", "crash": "crashed"}
BTN, BTN_HOVER = "#ebeae6", "#dddcd7"
SPEEDS = (0.5, 0.75, 1.0, 1.25, 1.5)
SPEED_LABEL = {0.5: "0.5×", 0.75: "0.75×", 1.0: "1×", 1.25: "1.25×", 1.5: "1.5×"}
DASH = (0, (5, 2.5))       # link 2's line style in the graphs (link 1 is solid)
MAX_OVERLAYS = 4
ROWS = 7                   # rows visible in the run list (scroll for more)
LINE_KEYS = ("x", "p1", "p2", "e1", "e2", "ex", "v", "a")


def _style(ax):
    ax.set_facecolor(BG)
    ax.grid(True, color=GRID, linewidth=0.8)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(RULE)
    ax.tick_params(colors=INK2, labelsize=8.5)


def _wrap_deg(a):
    """Angles for the graph: degrees in [-90, 270), with a gap (not a vertical line) at the wrap."""
    y = (np.degrees(a) + 90) % 360 - 90
    if len(y) > 1:
        y[1:][np.abs(np.diff(y)) > 180] = np.nan
    return y


def _clock(seconds):
    s = int(seconds)
    return f"{s // 60}:{s % 60:02d}"


def _when(ts):
    lt, today = time.localtime(ts), time.localtime()
    if lt[:3] == today[:3]:
        return time.strftime("%H:%M", lt)
    return f"{time.strftime('%b', lt)} {lt.tm_mday}"


def _short(name, n):
    return name if len(name) <= n else name[:n - 1] + "…"


class App:
    def __init__(self, sim: Sim, store: RunStore, speed=1.0, window=20.0, blit=None):
        import matplotlib.pyplot as plt
        from matplotlib.lines import Line2D
        from matplotlib.patches import Rectangle
        from matplotlib.widgets import Button, TextBox

        # free the keys this window uses from matplotlib's default shortcuts
        for name in ("keymap.home", "keymap.pan", "keymap.back", "keymap.forward",
                     "keymap.zoom", "keymap.grid", "keymap.yscale", "keymap.xscale"):
            if name in plt.rcParams:
                plt.rcParams[name] = [k for k in plt.rcParams[name]
                                      if k not in ("r", "p", " ", "-", "+", "=", "1", "2", "3", "4")]

        self.plt, self.sim, self.store, self.Line2D = plt, sim, store, Line2D
        self.paused, self.speed, self.W = False, speed, window
        self.t0 = 0.0
        self.debt, self.last = 0.0, time.perf_counter()
        self.lagging, self.slow = False, 0
        self.note, self.note_sim, self.note_wall = "", -1.0, -1e9   # the last message from a click
        self.trace = deque(maxlen=45)
        self.bgs = None
        self.state_sig = None
        self.rendered_t = -1.0
        self.dirty = True
        self.finished = False
        self.current = self._new_run_record()
        self.selected = self.current
        self.overlays = []            # earlier runs drawn in blue (at most MAX_OVERLAYS)
        self.scroll = 0
        self.confirm = None           # (action, run, deadline) while a click awaits its second click
        self._setting_name = False
        self.top_legend = None

        fig = self.fig = plt.figure(figsize=(12.8, 7.4), facecolor=BG)
        try:
            fig.canvas.manager.set_window_title("Double inverted pendulum on a cart")
        except Exception:
            pass
        self.use_blit = bool(getattr(fig.canvas, "supports_blit", False)) if blit is None else blit

        # ---------------- pendulum view ----------------
        ax = self.ax_p = fig.add_axes([0.012, 0.355, 0.465, 0.635])
        ax.set_facecolor(BG)
        ax.set_xlim(-0.595, 0.595)     # with equal scales this fills the panel's full width,
        ax.set_ylim(-0.47, 0.47)       # so the status lines are never cut off
        ax.set_aspect("equal", adjustable="box")
        ax.axis("off")
        d = sim.d
        ax.plot([-d.x_end, d.x_end], [0, 0], color=RULE, lw=3, solid_capstyle="round", zorder=1)
        for xs in (-d.x_end, d.x_end):
            ax.plot([xs, xs], [-0.03, 0.03], color=INK2, lw=3, zorder=1)
        for xs in (-d.x_soft, d.x_soft):
            ax.plot([xs, xs], [-0.02, 0.02], color=INK2, lw=1, ls=":", zorder=1)
        ax.text(d.x_end, -0.045, "end stop", ha="center", va="top", fontsize=7.5, color=INK2)
        ax.text(-d.x_end, -0.045, "end stop", ha="center", va="top", fontsize=7.5, color=INK2)
        self.cw, self.ch = 0.06, 0.035
        anim = []
        self.ghosts = []              # faded blue copies of the overlaid runs, at the same time
        for col in OVER:
            gc = Rectangle((0, 0), self.cw, self.ch, facecolor=col, alpha=0.22, edgecolor="none", zorder=2)
            ax.add_patch(gc)
            g1, = ax.plot([], [], color=col, alpha=0.35, lw=7, solid_capstyle="round", zorder=2)
            g2, = ax.plot([], [], color=col, alpha=0.35, lw=3.5, solid_capstyle="round", zorder=2)
            self.ghosts.append((gc, g1, g2))
            anim += [gc, g1, g2]
        self.cart = Rectangle((0, 0), self.cw, self.ch, facecolor=CART, edgecolor="none", zorder=3)
        ax.add_patch(self.cart)
        self.plan_ln, = ax.plot([], [], color="#9a9994", lw=2, ls=(0, (3, 2)), zorder=2)
        self.trace_ln, = ax.plot([], [], color=NOW, alpha=0.25, lw=1.2, zorder=2)
        self.link1, = ax.plot([], [], color=NOW_DARK, lw=7, solid_capstyle="round", zorder=4)
        self.link2, = ax.plot([], [], color=NOW, lw=3.5, solid_capstyle="round", zorder=5)
        self.joints, = ax.plot([], [], "o", color=BG, markeredgecolor=INK, markersize=6,
                               markeredgewidth=1.5, zorder=6)
        self.txt1 = ax.text(0.02, 0.985, "", transform=ax.transAxes, fontsize=10.5, color=INK, va="top")
        self.txt2 = ax.text(0.02, 0.935, "", transform=ax.transAxes, fontsize=9.5, color=INK2, va="top")
        self.txt3 = ax.text(0.02, 0.89, "", transform=ax.transAxes, fontsize=9.5, color="#8a5cf6", va="top")
        self.txt4 = ax.text(0.02, 0.015, "", transform=ax.transAxes, fontsize=9.5, color=INK2,
                            va="bottom", family="monospace")
        self.txt5 = ax.text(0.02, 0.07, "", transform=ax.transAxes, fontsize=7, color=INK2, va="bottom")
        self.txt5.set_text(sim.world.summary())
        anim += [self.cart, self.plan_ln, self.trace_ln, self.link1, self.link2, self.joints,
                 self.txt1, self.txt2, self.txt3, self.txt4]
        self._graphs_drawn = -1.0

        # ---------------- graphs ----------------
        left, width = 0.535, 0.445
        top, h, gap = 0.94, 0.124, 0.036
        specs = [("Cart position x [m]", (-0.28, 0.28)),
                 ("Link angles from upright [deg]", (-100, 280)),
                 ("Close-up: off the target or the plan [deg]", (-2.5, 2.5)),
                 ("Cart speed ẋ [m/s]", (-1.15, 1.15)),
                 ("Commanded cart acceleration u [m/s²]", (-17.5, 17.5))]
        self.gax = []
        y = top
        for title, ylim in specs:
            y -= h
            g = fig.add_axes([left, y, width, h], sharex=self.gax[0] if self.gax else None)
            _style(g)
            g.set_title(title, loc="left", fontsize=9.5, color=INK, pad=3)
            g.set_ylim(*ylim)
            g.tick_params(labelbottom=False)
            self.gax.append(g)
            y -= gap
        ax_x, ax_a, ax_c, ax_v, ax_u = self.gax
        for lim, ls in ((d.x_soft, "--"), (d.x_end, ":")):
            for sgn in (-1, 1):
                ax_x.axhline(sgn * lim, color=INK2, lw=0.9, ls=ls)
        ax_a.set_yticks([-90, 0, 90, 180, 270])
        ax_a.set_yticklabels(["−90", "0 up", "90", "180 down", "270"])
        ax_c.axhline(0, color=INK2, lw=0.8)
        ax_c.set_yticks([-2, -1, 0, 1, 2])
        cx = self.ax_cx = ax_c.twinx()
        cx.set_ylim(-25, 25)
        cx.set_yticks([-20, 0, 20])
        cx.tick_params(colors=INK2, labelsize=7.5)
        for side in ("top", "left", "bottom"):
            cx.spines[side].set_visible(False)
        cx.spines["right"].set_color(RULE)
        for sgn in (-1, 1):
            ax_v.axhline(sgn * d.v_max, color=INK2, lw=0.9, ls="--")
            ax_u.axhline(sgn * d.a_max, color=INK2, lw=0.9, ls="--")
        homes = {"x": ax_x, "p1": ax_a, "p2": ax_a, "e1": ax_c, "e2": ax_c, "ex": cx, "v": ax_v, "a": ax_u}
        style = {"p2": DASH, "e2": DASH, "ex": ":"}
        width_now = {"x": 1.4, "p1": 1.5, "p2": 1.5, "e1": 1.3, "e2": 1.3, "ex": 1.1, "v": 1.4, "a": 1.1}
        self.ln = {k: homes[k].plot([], [], color=NOW, lw=width_now[k], ls=style.get(k, "-"), zorder=3)[0]
                   for k in LINE_KEYS}
        self.ov = [{k: homes[k].plot([], [], color=col, alpha=OVER_ALPHA, lw=1.1, ls=style.get(k, "-"),
                                     zorder=2, visible=False)[0] for k in LINE_KEYS} for col in OVER]
        k1 = Line2D([], [], color=INK, lw=1.4, label="φ₁ link 1")
        k2 = Line2D([], [], color=INK, lw=1.4, ls=DASH, label="φ₂ link 2")
        ax_a.legend(handles=[k1, k2], loc="upper right", fontsize=8, frameon=False, ncol=2, borderaxespad=0.1)
        c1 = Line2D([], [], color=INK, lw=1.3, label="φ₁")
        c2 = Line2D([], [], color=INK, lw=1.3, ls=DASH, label="φ₂")
        c3 = Line2D([], [], color=INK, lw=1.1, ls=":", label="cart (mm, right)")
        ax_c.legend(handles=[c1, c2, c3], loc="lower right", bbox_to_anchor=(1.0, 1.0), fontsize=7.5,
                    frameon=False, ncol=3, borderaxespad=0.15, handlelength=1.8, columnspacing=1.0)
        # mode strip: this run on top, the first overlay underneath
        ms = self.ax_m = fig.add_axes([left, 0.075, width, 0.04], sharex=self.gax[0])
        ms.set_facecolor(BG)
        ms.set_ylim(0, 1)
        ms.set_yticks([0.28, 0.72])
        ms.set_yticklabels(["overlay", "now"])
        for side in ("top", "right", "left"):
            ms.spines[side].set_visible(False)
        ms.spines["bottom"].set_color(RULE)
        ms.tick_params(colors=INK2, labelsize=8.5)
        ms.tick_params(axis="y", length=0, labelsize=7)
        ms.set_title("Controller mode", loc="left", fontsize=9.5, color=INK, pad=3)
        ms.annotate("time [s]", xy=(0, 0), xycoords="axes fraction", xytext=(-16, -3.5),
                    textcoords="offset points", ha="right", va="top", fontsize=8.5, color=INK2)
        self.ln_mode = {m: ms.plot([], [], color=MODE_COLOR[m], lw=7, solid_capstyle="butt")[0] for m in MODES}
        self.ov_mode = {m: ms.plot([], [], color=MODE_COLOR[m], lw=4.5, alpha=0.4, solid_capstyle="butt",
                                   visible=False)[0] for m in MODES}
        handles = [Line2D([], [], color=MODE_COLOR[m], lw=6, label=MODE_LABEL[m]) for m in MODES[:4]]
        ms.legend(handles=handles, loc="lower right", bbox_to_anchor=(1.0, 1.0), ncol=4,
                  fontsize=7.5, frameon=False, borderaxespad=0.2, handlelength=1.2, columnspacing=1.0)
        self.gax[0].set_xlim(0, self.W)
        anim += [*self.ln.values(), *self.ln_mode.values()]

        # ---------------- controls ----------------
        def button(rect, label, cb, fs=10):
            bax = fig.add_axes(rect)
            b = Button(bax, label, color=BTN, hovercolor=BTN_HOVER)
            b.label.set_fontsize(fs)
            b.label.set_color(INK)
            for sp in bax.spines.values():
                sp.set_visible(False)
            b.on_clicked(cb)
            return b

        fig.text(0.015, 0.333, "Simulation", fontsize=9, color=INK2)
        self.b_pause = button([0.015, 0.272, 0.066, 0.05], "Pause", lambda e: self.toggle_pause())
        self.b_reset = button([0.085, 0.272, 0.066, 0.05], "Reset", lambda e: self.reset())
        self.b_push = button([0.155, 0.272, 0.071, 0.05], "Push", lambda e: self.push())
        fig.text(0.015, 0.252, "Speed", fontsize=9, color=INK2)
        self.b_speed = {}
        for i, sp in enumerate(SPEEDS):
            self.b_speed[sp] = button([0.015 + i * 0.0428, 0.205, 0.0392, 0.042], SPEED_LABEL[sp],
                                      lambda e, sp=sp: self.set_speed(sp), fs=8.5)
        fig.text(0.015, 0.187, "Go to equilibrium (link 1 on the cart)", fontsize=9, color=INK2)
        self.b_eq = {}
        for i, name in enumerate(EQ):
            r, c = divmod(i, 2)
            self.b_eq[name] = button([0.015 + c * 0.107, 0.118 - r * 0.067, 0.104, 0.062],
                                     f"{name}\n{EQ_SHORT[name]}", lambda e, n=name: self.go(n), fs=9)
        fig.text(0.015, 0.028, "space pause · −/+ speed · 1–4 DD DU UD UU\np push · r reset · ↑/↓ scroll runs",
                 fontsize=7.5, color=INK2, va="center", linespacing=1.5)

        # ---------------- run history ----------------
        fig.text(0.24, 0.333, "Runs", fontsize=9, color=INK2)
        self.scroll_txt = fig.text(0.485, 0.333, "", fontsize=7.5, color=INK2, ha="right")
        ra = self.ax_runs = fig.add_axes([0.24, 0.118, 0.245, 0.205])
        ra.set_xlim(0, 1)
        ra.set_ylim(ROWS, 0)
        ra.set_facecolor(BG)
        ra.set_xticks([])
        ra.set_yticks([])
        for sp in ra.spines.values():
            sp.set_color(RULE)
        self.rows_art = []
        for i in range(ROWS):
            bg = Rectangle((0, i), 1, 1, facecolor=PANEL, edgecolor="none", visible=False, zorder=0)
            ra.add_patch(bg)
            if i:
                ra.plot([0, 1], [i, i], color=GRID, lw=0.6, zorder=1)
            box = Rectangle((0.016, i + 0.2), 0.041, 0.6, facecolor="white", edgecolor=INK2, lw=0.8, zorder=2)
            ra.add_patch(box)
            mark = ra.text(0.0365, i + 0.53, "", ha="center", va="center", fontsize=8.5, color="white",
                           fontweight="bold", zorder=3)
            name = ra.text(0.075, i + 0.53, "", ha="left", va="center", fontsize=8.5, color=INK, zorder=3)
            kept = ra.text(0.635, i + 0.53, "", ha="left", va="center", fontsize=7.5, color=KEPT,
                           fontweight="bold", zorder=3)
            info = ra.text(0.985, i + 0.53, "", ha="right", va="center", fontsize=7.5, color=INK2, zorder=3)
            self.rows_art.append((bg, box, mark, name, kept, info))
        self.cur_info = ra.text(0.985, 0.53, "", ha="right", va="center", fontsize=7.5, color=NOW, zorder=3)
        anim.append(self.cur_info)
        self.empty_txt = ra.text(0.5, 2.1, "Reset ends this run and starts a new one.\nFinished runs "
                                 "line up here, ready to\nrename, keep, or overlay in blue.",
                                 ha="center", va="center", fontsize=8, color=INK2, style="italic",
                                 linespacing=1.5, zorder=3)
        fig.text(0.24, 0.089, "Name", fontsize=8.5, color=INK2, va="center")
        self._typing_before = False
        fig.canvas.mpl_connect("button_press_event", self._pre_click)   # runs before the box's own
        self.tb = TextBox(fig.add_axes([0.272, 0.071, 0.213, 0.036]), "", initial=self.current.name,
                          color="white", hovercolor="#f7f6f3")
        self.tb.text_disp.set_fontsize(8.5)
        self.tb.on_submit(self._rename)
        self.b_keep = button([0.24, 0.017, 0.105, 0.042], "Keep across sessions", lambda e: self._keep(), fs=8)
        self.b_delete = button([0.35, 0.017, 0.058, 0.042], "Delete", lambda e: self._delete(), fs=8)
        self.b_clear = button([0.413, 0.017, 0.072, 0.042], "Clear overlays", lambda e: self._clear(), fs=8)

        self.anim = anim
        self.blit_axes = [self.ax_p, *self.gax, ms, ra]
        for a in anim:
            a.set_animated(self.use_blit)

        fig.canvas.mpl_connect("draw_event", self._on_draw)
        fig.canvas.mpl_connect("key_press_event", self._on_key)
        fig.canvas.mpl_connect("button_press_event", self._on_click)
        fig.canvas.mpl_connect("scroll_event", self._on_scroll)
        fig.canvas.mpl_connect("close_event", self._on_close)
        self._update_legend()
        self._draw_runs(redraw=False)
        self._update_buttons(force=True)
        self.timer = fig.canvas.new_timer(interval=15)
        self.timer.add_callback(self._tick)
        self.timer.start()

    # ---------------- simulation actions ----------------

    def toggle_pause(self):
        self.paused = not self.paused
        self.last = time.perf_counter()
        self.dirty = True
        self._update_buttons(force=True)
        self._render()

    def set_speed(self, sp):
        self.speed = sp
        self.dirty = True
        self._update_buttons(force=True)
        self._render()

    def go(self, name):
        self._message(self.sim.request(name))
        self._update_buttons()
        self._render()

    def push(self):
        if self.sim.ctrl.mode != "crash":
            self.sim.push()
            self._render()

    def reset(self):
        """Finish this run (it goes into the list) and start a new, freshly random one."""
        msg = self._finish_run()
        self.sim.new_run()
        self.current = self._new_run_record()
        self.selected = self.current
        self.confirm = None
        self._set_name_box(self.current.name)
        self.t0, self.debt = 0.0, 0.0
        self.trace.clear()
        self.note = ""
        if msg:
            self._message(msg)
        self.gax[0].set_xlim(0, self.W)
        self.txt5.set_text(self.sim.world.summary())
        self._update_overlay_lines()
        self._update_legend()
        self._draw_runs(redraw=False)
        self.dirty = True
        self._update_buttons(force=True)
        self._render()

    def _message(self, text):
        self.note, self.note_sim, self.note_wall = text, self.sim.t, time.perf_counter()
        self.dirty = True

    def _on_key(self, event):
        if self.tb.capturekeystrokes:       # typing a name: the keys belong to the box
            return
        k = event.key
        if k == " ":
            self.toggle_pause()
        elif k in ("+", "="):
            i = SPEEDS.index(self.speed)
            self.set_speed(SPEEDS[min(i + 1, len(SPEEDS) - 1)])
        elif k == "-":
            i = SPEEDS.index(self.speed)
            self.set_speed(SPEEDS[max(i - 1, 0)])
        elif k in ("1", "2", "3", "4"):
            self.go(list(EQ)[int(k) - 1])
        elif k == "p":
            self.push()
        elif k == "r":
            self.reset()
        elif k in ("up", "down"):
            self.scroll += -1 if k == "up" else 1
            self._draw_runs()

    # ---------------- run history ----------------

    def _new_run_record(self):
        sim = self.sim
        r = Run(self.store.next_num(), seed=sim.seed)
        r.world, r.summary = sim.world.as_dict(), sim.world.summary()
        return r

    def _snapshot(self, r: Run):
        sim = self.sim
        r.data, r.duration = sim.data(), sim.t
        r.events = list(sim.ctrl.events)

    def _finish_run(self):
        """Move the run in progress into the session's list. Returns a message, or None."""
        r = self.current
        self._snapshot(r)
        if r.duration < 0.5 and not r.keep_when_done and r.name == f"Run {r.num}":
            return None                     # a stray double Reset: not worth a row
        msg = self.store.add(r)
        return msg or f"{r.name} is in the list on the left ({_clock(r.duration)})"

    def finish(self):
        """The window is closing: a run marked for keeping is saved, the rest are let go."""
        if self.finished:
            return
        self.finished = True
        r = self.current
        if r.keep_when_done:
            self._snapshot(r)
            print(self.store.add(r))

    def _on_close(self, event):
        try:
            self.timer.stop()
        finally:
            self.finish()

    def _rows(self):
        return [self.current] + self.store.runs

    def _draw_runs(self, redraw=True):
        rows = self._rows()
        n = len(rows)
        self.scroll = max(0, min(self.scroll, n - ROWS))
        for i, (bg, box, mark, name, kept, info) in enumerate(self.rows_art):
            idx = self.scroll + i
            show = idx < n
            for a in (bg, box, mark, name, kept, info):
                a.set_visible(show)
            if not show:
                continue
            r = rows[idx]
            bg.set_visible(r is self.selected)
            if r is self.current:
                box.set_visible(False)
                mark.set_text("●")
                mark.set_color(NOW)
                name.set_text(_short(r.name, 22))
                name.set_color(NOW)
                kept.set_text("keep" if r.keep_when_done else "")
                info.set_text("")
            else:
                slot = self.overlays.index(r) if r in self.overlays else None
                box.set_facecolor("white" if slot is None else OVER[slot])
                box.set_edgecolor(INK2 if slot is None else OVER[slot])
                mark.set_text("" if slot is None else "✓")
                mark.set_color("white")
                name.set_text(_short(r.name, 22))
                name.set_color(INK)
                kept.set_text("kept" if r.kept else "")
                info.set_text(f"{_clock(r.duration)} · {_when(r.created)}")
        self.cur_info.set_visible(self.scroll == 0)
        if n > ROWS:
            self.scroll_txt.set_text(f"tick = overlay · {self.scroll + 1}–"
                                     f"{min(n, self.scroll + ROWS)} of {n}, scroll ↑↓")
        else:
            self.scroll_txt.set_text("tick = overlay in blue · click a name = select")
        self.empty_txt.set_visible(n == 1)
        self._update_run_buttons()
        if redraw:
            self._full_redraw()

    def _update_run_buttons(self):
        r, c = self.selected, self.confirm
        pending = c[0] if c and c[1] is r and time.perf_counter() < c[2] else None
        if r is self.current:
            label, on = ("✓ Will be kept", True) if r.keep_when_done else ("Keep when it ends", False)
        elif pending == "unkeep":
            label, on = "Click again: un-keep", None
        else:
            label, on = ("✓ Kept across sessions", True) if r.kept else ("Keep across sessions", False)
        self.b_keep.label.set_text(label)
        self._paint(self.b_keep, KEPT if on else "#c0392b" if on is None else None)
        self.b_delete.label.set_text("Click again" if pending == "delete" else "Delete")
        self._paint(self.b_delete, "#c0392b" if pending == "delete" else None)
        if r is self.current:
            self.b_delete.label.set_color(RULE)

    def _select(self, r):
        self.selected = r
        self.confirm = None
        self._set_name_box(r.name)
        self._draw_runs()

    def _set_name_box(self, text):
        self._setting_name = True
        try:
            self.tb.set_val(text)
        finally:
            self._setting_name = False

    def _rename(self, text):
        if self._setting_name:
            return
        if self.tb.capturekeystrokes:       # Enter: leave the box so the shortcut keys work again
            self._setting_name = True
            try:
                self.tb.stop_typing()
            finally:
                self._setting_name = False
        r = self.selected
        name = " ".join(str(text).split())[:40]
        if not name or name == r.name:
            if not name:
                self._set_name_box(r.name)
            return
        if r is self.current or r not in self.store.runs:
            r.name = name
            msg = f"Renamed to “{name}”"
        else:
            msg = self.store.rename(r, name)
        self._message(msg)
        self._update_legend()
        self._draw_runs()

    def _confirmed(self, action, r):
        """Destructive clicks need a second click within 4 s."""
        now = time.perf_counter()
        c = self.confirm
        if c and c[0] == action and c[1] is r and now < c[2]:
            self.confirm = None
            return True
        self.confirm = (action, r, now + 4.0)
        if action == "delete":
            self._message(f"Click Delete again to delete {r.name}"
                          + (" and its saved files" if r.kept else ""))
        else:
            self._message(f"Click again to stop keeping {r.name}: its saved files will be deleted "
                          "(it stays in this session's list)")
        self._draw_runs()
        return False

    def _keep(self):
        r = self.selected
        if r is self.current:
            r.keep_when_done = not r.keep_when_done
            msg = (f"{r.name} will be kept across sessions when it ends (Reset, or closing the window)"
                   if r.keep_when_done else f"{r.name} will not be kept")
        elif r.kept:
            if not self._confirmed("unkeep", r):
                return
            msg = self.store.unsave(r)
        else:
            msg = self.store.save(r)
        self._message(msg)
        self._draw_runs()

    def _delete(self):
        r = self.selected
        if r is self.current:
            self._message("That is the run in progress: press Reset to finish it and start a new one")
            return
        if not self._confirmed("delete", r):
            return
        msg = self.store.delete(r)
        if r in self.overlays:
            self.overlays.remove(r)
        self.selected = self.current
        self._set_name_box(self.current.name)
        self._message(msg)
        self._overlays_changed()

    def _clear(self):
        if self.overlays:
            self.overlays = []
            self._message("Overlays cleared")
            self._overlays_changed()

    def _toggle_overlay(self, r):
        if r in self.overlays:
            self.overlays.remove(r)
        else:
            try:
                data = self.store.load(r)
            except Exception as exc:
                self._message(f"Could not read {r.name}: {exc}")
                return
            if data is None or len(data["t"]) < 2:
                self._message(f"{r.name} has no data to show")
                return
            if len(self.overlays) >= MAX_OVERLAYS:
                gone = self.overlays.pop(0)
                self._message(f"Up to {MAX_OVERLAYS} overlays at once: took {gone.name} off")
            self.overlays.append(r)
        self._overlays_changed()

    def _overlays_changed(self):
        self._update_overlay_lines()
        self._update_legend()
        self._draw_runs()

    def _pre_click(self, event):
        tb = getattr(self, "tb", None)
        self._typing_before = bool(tb is not None and tb.capturekeystrokes)

    def _on_click(self, event):
        if event.inaxes is self.tb.ax:
            if self.tb.capturekeystrokes and not self._typing_before:
                self._set_name_box("")      # start from an empty box: just type the new name
                self.tb.cursor_index = 0
            return
        if event.inaxes is not self.ax_runs or event.button != 1 or event.xdata is None:
            return
        i = int(event.ydata)
        idx = self.scroll + i
        rows = self._rows()
        if not 0 <= i < ROWS or idx >= len(rows):
            return
        r = rows[idx]
        if event.xdata < 0.07 and r is not self.current:
            self._toggle_overlay(r)
        else:
            self._select(r)

    def _on_scroll(self, event):
        if event.inaxes is self.ax_runs:
            self.scroll += -1 if event.button == "up" else 1
            self._draw_runs()

    def _update_overlay_lines(self):
        """Overlaid runs are static lines (redrawn only when the graphs page or the choice
        changes), so they cost nothing per frame."""
        for i, lines in enumerate(self.ov):
            if i >= len(self.overlays):
                for ln in lines.values():
                    ln.set_visible(False)
                continue
            d = self.overlays[i].data
            t = d["t"]
            i0 = max(0, int(np.searchsorted(t, self.t0)) - 1)
            i1 = min(len(t), int(np.searchsorted(t, self.t0 + self.W)) + 1)
            sl = slice(i0, i1, max(1, (i1 - i0) // 3000))
            tt = t[sl]
            for k, ln in lines.items():
                y = d[k][sl]
                if k in ("p1", "p2"):
                    y = _wrap_deg(y)
                elif k in ("e1", "e2"):
                    y = np.degrees(y)
                elif k == "ex":
                    y = 1000 * y
                ln.set_data(tt, y)
                ln.set_visible(True)
        has = bool(self.overlays)
        for m, ln in self.ov_mode.items():
            ln.set_visible(has)
            if has:
                d = self.overlays[0].data
                t = d["t"]
                i0 = max(0, int(np.searchsorted(t, self.t0)) - 1)
                i1 = min(len(t), int(np.searchsorted(t, self.t0 + self.W)) + 1)
                sl = slice(i0, i1, max(1, (i1 - i0) // 3000))
                ln.set_data(t[sl], np.where(d["mode"][sl] == MODES.index(m), 0.28, np.nan))

    def _update_legend(self):
        if self.top_legend is not None:
            self.top_legend.remove()
        L = self.Line2D
        handles = [L([], [], color=NOW, lw=2.4, label=f"{_short(self.current.name, 14)} (now)")]
        handles += [L([], [], color=OVER[i], lw=2.4, alpha=0.6, label=_short(r.name, 14))
                    for i, r in enumerate(self.overlays)]
        self.top_legend = self.fig.legend(handles=handles, loc="upper right", bbox_to_anchor=(0.982, 0.999),
                                          ncol=len(handles), fontsize=8, frameon=False, handlelength=1.6,
                                          columnspacing=1.2, borderaxespad=0.2)

    # ---------------- drawing ----------------

    def _on_draw(self, event):
        if not self.use_blit:
            return
        cv = self.fig.canvas
        self.bgs = [cv.copy_from_bbox(a.bbox) for a in self.blit_axes]
        self._draw_animated()

    def _draw_animated(self):
        for a in self.anim:
            if a.get_visible():
                a.axes.draw_artist(a)

    def _full_redraw(self):
        self.fig.canvas.draw_idle() if not self.use_blit else self.fig.canvas.draw()

    def _update_buttons(self, force=False):
        c = self.sim.ctrl
        lit = c.eq if c.mode == "hold" else None
        target = c.track.goal if c.mode == "move" else c.queued
        sig = (self.paused, self.speed, lit, target, c.mode == "crash")
        if sig == self.state_sig and not force:
            return
        self.state_sig = sig
        self.b_pause.label.set_text("Play" if self.paused else "Pause")
        self._paint(self.b_pause, "#2a78d6" if self.paused else None)
        for sp, b in self.b_speed.items():
            self._paint(b, INK if sp == self.speed else None)
        for name, b in self.b_eq.items():
            col = MODE_COLOR["hold"] if name == lit else MODE_COLOR["move"] if name == target else None
            self._paint(b, col)
            if c.mode == "crash":
                b.label.set_color("#b8b7b1")
        self._full_redraw()

    @staticmethod
    def _paint(b, col):
        if col is None:
            b.color, b.hovercolor = BTN, BTN_HOVER
            b.label.set_color(INK)
        else:
            b.color, b.hovercolor = col, col
            b.label.set_color("white")
        b.ax.set_facecolor(b.color)

    def _render(self):
        sim, c = self.sim, self.sim.ctrl
        rig = sim.world.plant
        L1, L2 = rig.L1, rig.L2
        x, p1, p2 = sim.s[0], sim.s[1], sim.s[2]
        ex, ey = x - L1 * math.sin(p1), L1 * math.cos(p1)
        tx, ty = ex - L2 * math.sin(p2), ey + L2 * math.cos(p2)
        self.cart.set_xy((x - self.cw / 2, -self.ch / 2))
        self.link1.set_data([x, ex], [0, ey])
        self.link2.set_data([ex, tx], [ey, ty])
        self.joints.set_data([x, ex], [0, ey])
        if sim.t != self.rendered_t:
            self.trace.append((tx, ty))
            self.rendered_t = sim.t
        self.trace_ln.set_data([p[0] for p in self.trace], [p[1] for p in self.trace])
        if c.mode == "move":
            Xr = c.track.X[min(c.k, c.track.n - 1)]
            gx = Xr[0] + c.shift
            gex, gey = gx - L1 * math.sin(Xr[1]), L1 * math.cos(Xr[1])
            self.plan_ln.set_data([gx, gex, gex - L2 * math.sin(Xr[2])],
                                  [0, gey, gey + L2 * math.cos(Xr[2])])
        else:
            self.plan_ln.set_data([], [])
        # the overlaid runs, where they were at this same moment of their run
        for i, (gc, g1, g2) in enumerate(self.ghosts):
            on = i < len(self.overlays)
            if on:
                d = self.overlays[i].data
                t = d["t"]
                j = int(np.searchsorted(t, sim.t))
                on = j < len(t)
            for a in (gc, g1, g2):
                a.set_visible(on)
            if on:
                gx, q1, q2 = d["x"][j], d["p1"][j], d["p2"][j]
                gex, gey = gx - L1 * math.sin(q1), L1 * math.cos(q1)
                gc.set_xy((gx - self.cw / 2, -self.ch / 2))
                g1.set_data([gx, gex], [0, gey])
                g2.set_data([gex, gex - L2 * math.sin(q2)], [gey, gey + L2 * math.cos(q2)])

        state = "PAUSED" if self.paused else "running"
        lag = "   (your computer is not keeping up: running slower)" if self.lagging else ""
        self.txt1.set_text(f"t = {sim.t:7.2f} s    speed {SPEED_LABEL[self.speed]}    {state}{lag}")
        self.txt2.set_text(c.describe() + (" · dashed: the plan" if c.mode == "move" else ""))
        ev = c.events[-1] if c.events else None
        msg = ev[1] if ev and sim.t - ev[0] < 6.0 else ""
        if self.note and time.perf_counter() - self.note_wall < 6.0 and (ev is None or self.note_sim >= ev[0]):
            msg = self.note
        self.txt3.set_text(msg)

        def deg(a):
            return (math.degrees(a) + 90) % 360 - 90
        self.txt4.set_text(f"x = {1000 * x:+6.1f} mm   φ₁ = {deg(p1):7.2f}°   φ₂ = {deg(p2):7.2f}°   "
                           f"u = {sim.a:+6.2f} m/s²")
        # the graphs (and the run list's clock) are redrawn about 12 times a second, the rig
        # every frame: that keeps the animation smooth on slower computers
        now = time.perf_counter()
        graphs = not self.use_blit or self.bgs is None or now - self._graphs_drawn > 0.08
        if graphs:
            self._graphs_drawn = now
            self.cur_info.set_text(f"now · {_clock(sim.t)}")
            n = sim.n_log
            Lg = sim.log
            t = Lg["t"][:n]
            i0 = int(np.searchsorted(t, self.t0))
            sl = slice(i0, n, max(1, (n - i0) // 1200))
            tt = t[sl]
            for k, ln in self.ln.items():
                y = Lg[k][sl]
                if k in ("p1", "p2"):
                    y = _wrap_deg(y)
                elif k in ("e1", "e2"):
                    y = np.degrees(y)
                elif k == "ex":
                    y = 1000 * y
                ln.set_data(tt, y)
            modes = Lg["mode"][sl]
            for i, m in enumerate(MODES):
                self.ln_mode[m].set_data(tt, np.where(modes == i, 0.72, np.nan))

        self._update_buttons()
        if self.use_blit:
            if self.bgs is None:
                self.fig.canvas.draw()
                return
            cv = self.fig.canvas
            axes = self.blit_axes if graphs else (self.ax_p,)
            for a, bg in zip(self.blit_axes, self.bgs):
                if a in axes:
                    cv.restore_region(bg)
            for a in self.anim:
                if a.get_visible() and (graphs or a.axes is self.ax_p):
                    a.axes.draw_artist(a)
            for a in axes:
                cv.blit(a.bbox)
        else:
            self.fig.canvas.draw_idle()

    def _tick(self):
        now = time.perf_counter()
        dt, self.last = now - self.last, now
        sim = self.sim
        if self.confirm and now > self.confirm[2]:      # a two-click action timed out
            self.confirm = None
            self._draw_runs()
        if not self.paused:
            # advance by the wall-clock time since the last frame, times the speed; a frame
            # that took longer than 0.1 s only advances 0.1 s (so a stall never jumps ahead)
            self.slow = self.slow + 1 if dt > 0.1 else 0
            self.lagging = self.slow >= 3          # several slow frames in a row
            self.debt += min(dt, 0.1) * self.speed
            n = int(self.debt / sim.lp.Ts)
            self.debt -= n * sim.lp.Ts
            sim.run(n)
            if sim.t > self.t0 + self.W:        # page the graphs forward
                while sim.t > self.t0 + self.W:
                    self.t0 += self.W / 2
                self.gax[0].set_xlim(self.t0, self.t0 + self.W)
                self._update_overlay_lines()
                self._full_redraw()
        if not self.paused or self.dirty:   # while paused, redraw only after a click
            self.dirty = False
            self._render()

    def show(self):
        self.plt.show()


# ======================================================================
# Checks and headless tests
# ======================================================================

def build_sim(rig_error=None, seed=None, replan=False, delay=None, noise=None, ideal=False,
              friction=1.0, log=print):
    model, drive, loop, tune, pl = Rig(), Drive(), Loop(), Tuning(), Planning()
    reality = Reality.ideal() if ideal else Reality()
    if delay is not None:
        loop.delay_steps = delay
    if noise is not None:
        reality.vibration = (noise, noise)
    if rig_error is not None:
        reality.param_error = rig_error
    if friction != 1.0:
        for name in ("fric_A", "fric_B", "visc_A", "visc_B"):
            setattr(reality, name, tuple(friction * v for v in getattr(reality, name)))
    lqr = design_lqr(model, loop, tune)
    hold_gains = design_hold_gains(model, loop, tune)
    plans = load_plans(model, pl, replan=replan, log=log)
    t0 = time.perf_counter()
    tracks = build_tracks(plans, model, loop, tune, lqr)
    log(f"Tracking gains for 12 transitions ready ({time.perf_counter() - t0:.1f} s)")
    return Sim(model, drive, loop, tune, reality, lqr, tracks, hold_gains, seed=seed)


def self_check(sim: Sim):
    ok = True
    rig, loop, tune = sim.model, sim.lp, sim.tn

    def report(good, text):
        nonlocal ok
        ok &= bool(good)
        print(f"  [{'ok' if good else 'FAIL'}] {text}")

    print("Self-checks")
    a1, a2, b1, b2, b12 = rig.lumped()
    good = np.allclose([a1, a2, b1, b2, b12], [0.01205, 0.0045, 1.845e-3, 6.35e-4, 7.2e-4], rtol=2e-3)
    report(good, f"lumped parameters a1={a1:.5f} a2={a2:.5f} b1={b1:.4e} b2={b2:.4e} b12={b12:.4e} "
                 "(guide: 0.01205, 0.0045, 1.845e-3, 6.35e-4, 7.2e-4)")

    A, B = jacobians(eq_state("UU"), 0.0, rig)
    ev = np.sort(np.linalg.eigvals(A[0]).real)
    good = np.allclose(ev[-2:], [6.3, 14.1], atol=0.06)
    report(good, f"upright growth rates {ev[-2]:.2f} and {ev[-1]:.2f} /s (guide: 6.3 and 14.1)")
    Ad, _ = jacobians(eq_state("DD"), 0.0, rig)
    w = np.sort(np.abs(np.linalg.eigvals(Ad[0]).imag))[-4::2]
    report(np.allclose(w, [6.3, 14.1], atol=0.06),
           f"hanging swing frequencies {w[0]:.2f} and {w[1]:.2f} rad/s (guide: 6.3 and 14.1)")

    Q, R = np.diag(tune.Q), np.array([[tune.R]])
    S = solve_continuous_are(A[0], B[0].reshape(6, 1), Q, R)
    Kc = (B[0].reshape(1, 6) @ S / tune.R)[0]
    guide_K = np.array([50.0, 237.3, -396.8, 41.7, 0.27, -37.5])
    report(np.allclose(Kc, guide_K, atol=0.06, rtol=2e-3),
           f"continuous LQR at UU K = {np.round(Kc, 2)} (guide: {guide_K})")
    Kd = sim.lqr["UU"].K
    report(abs(Kd[1] - 232) < 1.5 and abs(Kd[2] + 386) < 1.5,
           f"1 kHz LQR at UU, link gains {Kd[1]:.0f}, {Kd[2]:.0f} (guide: 232, -386)")

    acc = make_accel(replace(rig, d1=0.0, d2=0.0))
    s = [0.0, 2.0, -1.0, 0.0, 0.0, 0.0]
    E0 = energy(s[1], s[2], s[4], s[5], rig)
    h = loop.Ts / loop.substeps
    drift = 0.0
    for _ in range(int(10 / h)):
        s = rk4(s, 0.0, 0.0, h, acc)
        drift = max(drift, abs(energy(s[1], s[2], s[4], s[5], rig) - E0))
    rel = drift / (2 * rig.g * (a1 + a2))
    report(rel < 1e-5, f"energy drift over 10 s of chaotic free swing: {rel:.1e} of the DD-UU energy")

    for name in ("DU", "UD", "UU", "DD"):
        Ad_, Bd_ = c2d(*[m[0] for m in jacobians(eq_state(name), 0.0, rig)], loop.Ts)
        z = np.abs(np.linalg.eigvals(Ad_ - np.outer(Bd_, sim.lqr[name].K))).max()
        report(z < 1, f"closed loop stable at {name} (largest |z| = {z:.5f}), K = {np.round(sim.lqr[name].K, 1)}")
    for name, (K6, kz) in sim.hold_gains.items():
        Ad_, Bd_ = trim_system(rig, name, loop.Ts)
        z = np.abs(np.linalg.eigvals(Ad_ - Bd_ @ np.append(K6, kz)[None, :])).max()
        report(z < 1, f"balance with the trim stable at {name}: the trim learns with a "
                      f"{-loop.Ts / math.log(z):.1f} s time constant")

    print("\nThe simulated real rig")
    acc_p = make_plant_accel(rig)
    rng = np.random.default_rng(0)
    worst = 0.0
    for _ in range(200):
        p1, p2, w1, w2, u = rng.uniform(-4, 4, 5)
        am, ap = acc(p1, p2, w1, w2, u), acc_p(p1, p2, w1, w2, a1 * u, a2 * u, 0.0, 0.0)
        worst = max(worst, abs(am[0] - ap[0]), abs(am[1] - ap[1]))
    report(worst < 1e-9, f"without friction and disturbances its equations are the model's (to {worst:.0e})")
    re = sim.reality
    acc_f = make_plant_accel(rig, re.visc_A[1], re.visc_B[1], re.stick, re.breakaway[1], re.stribeck)
    s = [0.0, 2.0, -1.0, 0.0, 0.0, 0.0]
    E = E0 = energy(s[1], s[2], s[4], s[5], rig)
    rises = 0
    for _ in range(int(5 / h)):
        s = rk4_plant(s, 0.0, 0.0, 0.0, re.fric_A[1] * 1.6, re.fric_B[1] * 1.6, h, acc_f)
        E_new = energy(s[1], s[2], s[4], s[5], rig)
        rises += E_new > E + 1e-12
        E = E_new
    report(rises == 0 and E < E0, f"joint friction only ever removes energy (5 s of free swing: "
                                  f"{100 * (E0 - E) / (2 * rig.g * (a1 + a2)):.1f} % of the DD-UU energy lost)")

    def where(seed):
        sim.new_run(seed=seed)
        sim.run(1000)
        return tuple(sim.s)
    pa, pb, pc = where(11), where(12), where(11)
    report(pa == pc and pa != pb,
           f"no two runs alike: 1 s in, two seeds differ by {1000 * abs(pa[0] - pb[0]):.1f} mm and "
           f"{math.degrees(abs(pa[2] - pb[2])):.2f}° (and one seed repeats exactly)")
    sim.new_run()

    print("\nPlanned transitions (guide section 24 in brackets)")
    print("  move     turns [deg]   T [s]       effort          peak u [m/s^2]")
    for key, tr in sim.tracks.items():
        gT, gE, gP = GUIDE_TABLE[key]
        good = abs(tr.T - gT) < 1e-9 and abs(tr.effort - gE) < 0.05 * gE + 0.2 and abs(tr.peak - gP) < 0.3
        ok &= good
        print(f"  {key.replace('>', '→')}  {math.degrees(tr.turns[0]):+5.0f} {math.degrees(tr.turns[1]):+5.0f}"
              f"     {tr.T:.1f} ({gT:.1f})   {tr.effort:5.1f} ({gE:5.1f})   {tr.peak:4.1f} ({gP:4.1f})"
              f"   {'ok' if good else 'DIFFERENT'}")
    print("\nAll checks passed." if ok else "\nSOME CHECKS FAILED.")
    return ok


def test_transition(sim: Sim, a, b, seed=None, wait_max=12.0):
    """Start balanced at a (in a freshly drawn real rig), ask for b, and report whether it
    arrived and stayed."""
    sim.new_run(start_eq=a, seed=seed)
    c = sim.ctrl
    sim.run(int(0.3 / sim.lp.Ts))
    c.request(b)
    T = sim.tracks[f"{a}>{b}"].T
    peak_u = peak_x = 0.0
    started = arrived = None
    for _ in range(int((wait_max + T + 2.0) / sim.lp.Ts)):
        sim.step()
        peak_u, peak_x = max(peak_u, abs(sim.a)), max(peak_x, abs(sim.s[0]))
        if started is None and c.mode == "move":
            started = sim.t
        if c.mode == "hold" and c.eq == b and arrived is None:
            arrived = sim.t
        if arrived is not None and sim.t > arrived + 2.0:
            break
        if c.mode in ("brake", "crash"):
            break
    q1, q2 = EQ[b]
    err = max(abs(wrap(sim.s[1] - q1)), abs(wrap(sim.s[2] - q2)))
    good = arrived is not None and c.mode == "hold" and c.eq == b and err < math.radians(3)
    return good, dict(peak_u=peak_u, peak_x=peak_x, err=math.degrees(err), mode=c.mode,
                      wait=None if started is None else started - 0.3, seed=sim.seed,
                      last=c.events[-1][1] if c.events else "")


def balance_wobble(sim: Sim, eq, seed=None, T=10.0):
    """Balance at eq for T s (after 3 s to settle) and measure the micro-corrections."""
    sim.new_run(start_eq=eq, seed=seed)
    sim.run(3000)
    q1, q2 = EQ[eq]
    xs, e1, e2, us = [], [], [], []
    for _ in range(int(T / sim.lp.Ts)):
        sim.step()
        xs.append(sim.s[0])
        e1.append(wrap(sim.s[1] - q1))
        e2.append(wrap(sim.s[2] - q2))
        us.append(sim.a)
        if sim.ctrl.mode != "hold":
            break
    return dict(x=1000 * np.ptp(xs), e1=math.degrees(np.ptp(e1)), e2=math.degrees(np.ptp(e2)),
                u=float(np.std(us)), held=sim.ctrl.mode == "hold")


def run_tests(sim: Sim, trials=10, seed=None):
    rng = np.random.default_rng(seed)

    def seed_():
        return int(rng.integers(1, 2 ** 31 - 1))

    print(f"Every transition {trials} times, each time in a freshly drawn real rig (friction, model "
          "errors, encoder zero errors, drafts, vibration, table bumps):")
    all_ok, n_all = 0, 0
    for a, b in itertools.permutations(EQ, 2):
        res = [test_transition(sim, a, b, seed_()) for _ in range(trials)]
        n_ok = sum(g for g, _ in res)
        all_ok, n_all = all_ok + n_ok, n_all + trials
        waits = [r["wait"] for _, r in res if r["wait"] is not None]
        print(f"  {a} → {b}: {n_ok:3d}/{trials} caught   worst |u| {max(r['peak_u'] for _, r in res):4.1f} m/s², "
              f"widest |x| {1000 * max(r['peak_x'] for _, r in res):3.0f} mm, "
              f"longest wait for a calm start {max(waits, default=0):.1f} s")
        for g, r in res:
            if not g:
                print(f"      seed {r['seed']}: {r['mode']}: {r['last']}")
    print(f"{all_ok} of {n_all} caught.")

    print(f"\nAll 12 in a row, clicking the next one as soon as it arrives ({trials} random rigs):")
    tour = ["DD", "UU", "DU", "DD", "UD", "UU", "DD", "DU", "UD", "DU", "UU", "UD", "DD"]
    tours_ok, times = 0, []
    for _ in range(trials):
        sim.new_run(seed=seed_())
        c = sim.ctrl
        done = 0
        for target in tour[1:]:
            c.request(target)
            for _ in range(int(20 / sim.lp.Ts)):
                sim.step()
                if c.mode == "hold" and c.eq == target and not c.queued:
                    break
                if c.mode in ("brake", "crash"):
                    break
            if not (c.mode == "hold" and c.eq == target):
                print(f"  seed {sim.seed}: stopped on the way to {target}: {c.events[-1][1]}")
                break
            done += 1
        tours_ok += done == 12
        if done == 12:
            times.append(sim.t)
    print(f"  {tours_ok} of {trials} completed all 12"
          + (f", in {min(times):.0f}–{max(times):.0f} s of simulated time" if times else ""))

    print(f"\nMicro-corrections while balancing (peak to peak over 10 s, {trials} random rigs; median and worst):")
    print("          cart [mm]       link 1 [deg]    link 2 [deg]    u spread [m/s²]")
    held_all = True
    for eq in EQ:
        res = [balance_wobble(sim, eq, seed_()) for _ in range(trials)]
        held_all &= all(r["held"] for r in res)

        def mw(k):
            v = [r[k] for r in res]
            return f"{np.median(v):6.1f} ({max(v):5.1f})"
        print(f"  {eq}    {mw('x')}   {mw('e1')}   {mw('e2')}   {mw('u')}")
    sim.new_run()
    return all_ok == n_all and tours_ok == trials and held_all


# ======================================================================
# Command line
# ======================================================================

def main(argv=None):
    ap = argparse.ArgumentParser(description="Interactive double inverted pendulum on a cart.")
    ap.add_argument("--rig-error", type=float, default=None,
                    help="the real rig's 7 parameters are each up to this fraction off the model, "
                         "drawn anew every run (default 0.01)")
    ap.add_argument("--friction", type=float, default=1.0,
                    help="multiply the joint friction ranges, e.g. 3 for a stiff slip ring (default 1)")
    ap.add_argument("--ideal", action="store_true",
                    help="the guide's original twin: no friction, drafts, bumps, model or zero errors")
    ap.add_argument("--seed", type=int, default=None,
                    help="repeat one exact run (the first run uses this seed; normally every run is random)")
    ap.add_argument("--delay", type=int, default=None, help="angle measurement delay [ms] (default 1)")
    ap.add_argument("--noise", type=float, default=None,
                    help="fix the vibration std [m/s^2] (default: 0.10-0.35, drawn every run)")
    ap.add_argument("--speed", type=float, default=1.0, choices=SPEEDS, help="starting speed")
    ap.add_argument("--window", type=float, default=20.0, help="seconds of history shown in the graphs")
    ap.add_argument("--check", action="store_true", help="run the self-checks and exit")
    ap.add_argument("--test", action="store_true",
                    help="all 12 transitions in many random rigs, without a window (about a minute)")
    ap.add_argument("--trials", type=int, default=10, help="random rigs per transition for --test")
    ap.add_argument("--replan", action="store_true", help="re-plan the 12 transitions (needs casadi)")
    args = ap.parse_args(argv)

    sim = build_sim(args.rig_error, args.seed, args.replan, args.delay, args.noise, args.ideal, args.friction)
    if args.check:
        return 0 if self_check(sim) else 1
    if args.test:
        return 0 if run_tests(sim, args.trials, args.seed) else 1

    import matplotlib
    if matplotlib.get_backend().lower() in ("agg", "pdf", "svg", "ps", "cairo", "template"):
        sys.exit("No interactive matplotlib backend is available (got '%s')." % matplotlib.get_backend())
    store = RunStore(RUNS_DIR)
    kept = sum(r.kept for r in store.runs)
    print("Window controls: Pause/Play (space), speed buttons (- / +), DD DU UD UU buttons (1-4), "
          "Push (p), Reset (r)")
    print(f"Runs you keep are saved in {RUNS_DIR}" + (f" ({kept} there now)" if kept else ""))
    app = App(sim, store, speed=args.speed, window=args.window)
    app.show()
    app.finish()
    return 0


if __name__ == "__main__":
    sys.exit(main())
