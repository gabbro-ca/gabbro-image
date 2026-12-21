# Time migration, v1

Updated 2026-12-21 09:45 MST

Post-stack time migration of a 2-D stack (the core's issue #522).
The maintainer's word of 2026-12-21 puts it ahead of RTM in this
sibling's order of work: a stack in time needs no wave engine, so it
does not wait for `gabbro-wave`. The core makes what a migration
reads (`nmo`, `velan`, `dix`, `stack`); this sibling migrates. Each
section is a tool's specification: its rule, its reference case and
its tolerance, written before its code.

## 1. The section, the velocity and the image

- **The section** is a zero-offset section, a stack: axis 1 two-way
  time $t$ in seconds, starting at zero ($o_1 = 0$, $d_1 > 0$); axis
  2 the midpoint $x$, regularly spaced ($d_2 > 0$), in metres or any
  length unit. Axes beyond 2 are panels, each migrated alike and on
  its own.
- **The velocity** is the interval velocity $v(\tau)$ in vertical
  two-way time, in the unit of $d_2$ per second: one number, or one
  trace on the section's exact time axis (the same $n_1$, $d_1$ and
  $o_1$), as `dix` makes it from `velan`'s rms picks. It is the
  velocity of the medium; the halving of the exploding reflector is
  inside the operator.
- **The image** has the section's axes, axis 1 now vertical two-way
  time $\tau$. Float in is float out; double in, or a double velocity
  file, is double out (the core's issue #195).

## 2. phaseshift: migration by phase shift

The method of Gazdag (1978): the section is the upgoing field at the
surface of the exploding-reflector model, continued downward in the
frequency-wavenumber domain one time step at a time, and imaged at
each step as its value at $t = 0$. It is exact for a velocity that
varies with time only, at every dip up to 90 degrees.

**Transforms.** Each trace is padded with `padt=` zero samples ($n_1$
when not given) and the line with `padx=` zero traces (half of $n_2$,
rounded up, when not given), and each length is rounded up to the
next product of 2, 3 and 5: $N_t$ and $N_x$. The padding keeps
energy that moves past an end of the record from wrapping into the
other end. With $\omega_w = 2\pi w / (N_t d_1)$ and $k_m = 2\pi m / (N_x d_2)$,

$$D(\omega_w, k_m) = \sum_t \sum_x d(t, x)\, e^{-i \omega_w t}\, e^{-i k_m x},$$

for $w = 0, \dots, n_w - 1$, the frequencies below Nyquist up to
`fmax=` (all of them when not given): $n_w$ is the smaller of
$\lfloor (N_t + 1) / 2 \rfloor$ and $\lfloor f_{max} N_t d_1 \rfloor + 1$.
Nyquist itself is left out, since it has no sign to continue with.

**Continuation.** From $\tau_j$ to $\tau_{j+1} = \tau_j + d_1$, through
the interval velocity $v_j = v(\tau_j)$:

$$D \leftarrow D\, \exp\!\left(i\, \omega\, d_1 \sqrt{1 - \left(\frac{v_j k}{2 \omega}\right)^2}\right)$$

where $v_j |k| < 2 \omega$, and $D \leftarrow 0$ where not (the
evanescent field). At $\omega = 0$ only $k = 0$ passes, unchanged.

**Imaging.** The image at $\tau_j$ is the field at $t = 0$:

$$m(\tau_j, x) = \frac{1}{N_t N_x}\, \mathrm{Re} \sum_w c_w \sum_k D_j(\omega_w, k)\, e^{i k x},$$

with $c_0 = 1$ and $c_w = 2$ for $w > 0$, which counts each
frequency's negative twin. The image is written on the first $n_1$
samples and $n_2$ traces.

**The adjoint** (`adj=y`) is the exact adjoint of that operator, the
same transforms, continuation and weights: from an image to the
zero-offset section it models. It is named for what it is, as the
core's `slant inv=y` is its adjoint and not its inverse.

**Refused, before anything is written:** `v=` and `vel=` both, or
neither; `v=` not finite or not above zero; `vel=` not one trace on
the section's exact time axis, or a sample of it not finite or not
above zero; $o_1$ not zero; $d_1$ not above zero, or $d_2$ not above
zero when the padded line has more than one trace; `fmax=` not
finite or not above zero; `padt=` or `padx=` below zero; a type
other than float or double.

**Reference cases and tolerances.**

- **P1, a point diffractor in a constant velocity.** A Ricker wavelet
  on each trace at $t(x) = \sqrt{\tau_0^2 + 4 (x - x_0)^2 / v^2}$,
  delayed exactly in frequency: the peak of the image's envelope
  along $\tau$ is at $(\tau_0, x_0)$ within one sample and one trace,
  and above 70 percent of the image's energy is within five samples
  and five traces of it, where below 10 percent of the section's is.
- **P2, a dipping plane in a constant velocity.** An event of slope
  $p = dt/dx$ in the section comes out with slope $q = (2/v) \tan\theta$,
  where $\sin\theta = v p / 2$, within 2 percent over the middle of
  the line.
- **P3, a point diffractor below a velocity step.** Two flat layers in
  vertical time with a strong step, the zero-offset times traced
  through them by Snell's law, so the moveout is not a hyperbola.
  Migrated with `vel=` the layers' interval velocity, the envelope's
  peak is at $(\tau_0, x_0)$ within one sample and one trace, and
  above 45 percent of the energy is within two samples and two traces
  of it, a share the best constant velocity does not reach. A spike
  at the apex modeled with `adj=y` peaks on every trace within one
  sample of the traced time, which no hyperbola of one velocity does.
- **P4, the adjoint.** For random double $d$ and $m$, the dot-product
  test: $\langle M d, m \rangle$ and $\langle d, M^T m \rangle$ agree
  to $10^{-9}$ of their size.
- **P5, the bookkeeping.** `v=` and a `vel=` file of the same number
  give the same bytes; two panels give each panel's own migration;
  `padt=` and `padx=` at their defaults, and `fmax=` above Nyquist,
  give the bytes of the defaults; float in is float out, double in or
  a double `vel=` is double out.
- **P6, every refusal by its line,** before the output exists.

## References

- Gazdag, J., 1978, Wave equation migration with the phase-shift
  method: Geophysics, 43, 1342-1351, doi:10.1190/1.1440899.
