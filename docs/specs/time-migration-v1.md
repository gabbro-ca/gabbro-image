# Time migration, v1

Updated 2026-12-21 10:43 MST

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
- **The velocity** is in the unit of $d_2$ per second, the velocity of
  the medium; the halving of the exploding reflector is inside each
  operator. Each tool takes the velocity its method needs:
  `phaseshift` the interval velocity $v(\tau)$ in vertical two-way
  time, one number or one trace on the section's exact time axis (the
  same $n_1$, $d_1$ and $o_1$), as `dix` makes it from `velan`'s rms
  picks; `kirchhoff` the rms velocity $v(\tau, x)$ as `velan` picks it,
  one number, one such trace, or a panel on the section's exact axes
  1 and 2; `stolt` one number.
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
when not given) and the line with `padx=` zero traces ($n_2$ when
not given), and each length is rounded up to the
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

## 3. kirchhoff: migration by diffraction summation

The 2-D Kirchhoff integral of Schneider (1978) in time: each image
point is the sum of the section along the zero-offset diffraction
hyperbola of a point there, weighted for the obliquity and the
spreading of a line source, after a half derivative in time. The rms
velocity is taken at the image point, so it may vary along the line
as well as in time; the hyperbola is the straight-ray one, which is
what time migration assumes.

**The sum.** With $v = v(\tau_0, x_0)$ and $t = \sqrt{\tau_0^2 + 4 (x - x_0)^2 / v^2}$,

$$m(\tau_0, x_0) = \frac{d_2}{\sqrt{2 \pi}} \sum_x \frac{\tau_0}{t}\, \frac{2}{v \sqrt{t}}\, \tilde d(t, x),$$

over the traces with $|x - x_0|$ at most `aperture=` (every trace
when not given), the times $t$ within the record, and the dips with
$\tau_0 / t \ge \cos\theta_{max}$, $\theta_{max}$ = `angle=` (90
degrees when not given). $\tilde d$ is the trace through the half
derivative $(-i \omega)^{1/2}$, with forward transforms $e^{-i \omega t}$,
on the trace padded to the next product of 2, 3 and 5 at or above
twice $n_1$; it is read at $t$ by linear interpolation. The image at
$\tau_0 = 0$ is zero, its obliquity being zero there. Nothing filters
against operator aliasing: where the traces are too far apart for
the steepest dips, `angle=` limits them.

**The adjoint** (`adj=y`) spreads each image sample along the same
hyperbola with the same weights and interpolation, then takes the
half derivative's conjugate: the exact adjoint.

**Refused, before anything is written:** as sect. 2 for the velocity,
the type, $o_1$, $d_1$ and $d_2$, with `vel=` one trace or a panel on
the section's exact axes 1 and 2; fewer than two time samples;
`aperture=` not finite or below zero; `angle=` not above 0 or above
90.

**Reference cases and tolerances.**

- **K1, a point diffractor in a constant velocity,** as P1: the
  envelope's peak at the apex within one sample and one trace, and
  above 70 percent of the energy within five samples and five traces
  of it.
- **K2, a dipping plane,** as P2: the migrated slope within 2 percent.
- **K3, against phaseshift.** A band-limited point at the apex,
  modeled by `phaseshift adj=y`, migrated by both: the images
  correlate above 0.98 near the apex, and their amplitudes agree
  within 10 percent. This holds the half derivative's phase and the
  weights, which the envelope tests do not.
- **K4, a velocity that varies along the line.** Two diffractors, each
  under its own constant velocity, 1800 and 2600 m/s, the section the
  sum of their hyperbolas: migrated with `vel=` a panel of those
  velocities by halves of the line, each collapses to its apex within
  one sample and one trace with above 40 percent of the energy near
  it within two samples and two traces, where any one velocity leaves
  one of them below 20 percent.
- **K5, the adjoint.** The dot-product test as P4, with a random panel
  of velocity, and again with `aperture=` and `angle=`.
- **K6, the bookkeeping.** `v=`, a `vel=` trace and a `vel=` panel of
  the same number give the same image; `angle=90` and an aperture
  past the line give the defaults' image; two panels each give their
  own; the types as sect. 1.
- **K7, every refusal by its line,** before the output exists.

## 4. stolt: migration by change of variable

Stolt's (1978) method for a constant velocity: in the
frequency-wavenumber domain, migration is a change of the frequency
variable. With $c = v / 2$, the image's frequency $\omega_\tau$ at
wavenumber $k$ is the section's at

$$\omega = \mathrm{sgn}(\omega_\tau) \sqrt{\omega_\tau^2 + c^2 k^2},$$

times the Jacobian $\omega_\tau / \omega$. The transforms are sect.
2's, the section padded with `padt=` zero samples (twice $n_1$ when not
given) and `padx=` zero traces ($n_2$), each length
rounded up to the next product of 2, 3 and 5; the spectrum is read at
$\omega$ by four-point Lagrange interpolation, a tap at or past
Nyquist reading zero, and Nyquist itself is zero. The padding of the
trace is what makes the spectrum fine enough to interpolate, which
is why its default is twice sect. 2's. The image is the transform
back, its real part on the first $n_1$ samples and $n_2$ traces.

**The adjoint** (`adj=y`) takes the same transforms with the change of
variable transposed: the exact adjoint.

**Refused, before anything is written:** `v=` not given, not finite or
not above zero; a type, $o_1$, $d_1$, $d_2$, `padt=` or `padx=` as in
sect. 2.

**Reference cases and tolerances.**

- **S1, a point diffractor,** as P1.
- **S2, against phaseshift.** Two band-limited points, modeled by
  `phaseshift adj=y` and migrated by both at their defaults: the
  images correlate above 0.98 and differ by less than 20 percent of
  phaseshift's (0.992 and 14 percent here; four times $n_1$ of
  padding gives 0.994 and 12).
- **S3, a dipping plane,** as P2.
- **S4, the adjoint,** the dot-product test as P4, at the defaults and
  with small paddings.
- **S5, the bookkeeping:** two panels each give their own image,
  `padx=` at its default gives the defaults' image, and the types as
  sect. 1.
- **S6, every refusal by its line,** before the output exists.

## References

- Gazdag, J., 1978, Wave equation migration with the phase-shift
  method: Geophysics, 43, 1342-1351, doi:10.1190/1.1440899.
- Schneider, W. A., 1978, Integral formulation for migration in two
  and three dimensions: Geophysics, 43, 49-76, doi:10.1190/1.1440828.
- Stolt, R. H., 1978, Migration by Fourier transform: Geophysics, 43,
  23-48, doi:10.1190/1.1440826.
