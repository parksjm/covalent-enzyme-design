# Direct55ps sharp-peak audit

Observation: 1 December 2026. This is a derived diagnostic of the existing
63-window/63,000-frame common55ps dataset, with the first5ps removed once.
No dynamics, umbrella centers, original files or primary figures were changed.

The maximum at hard progress **0.4125** is plotted point27 (counting all60bins),
not native window020. Native020 is progress-ranked20, median0.27214; plotted
point20 is0.2375, PMF3.53835kcal/mol. Interpret “window20” conditionally unless
the figure's label mapping establishes a different feature.

The peak has **15frames, Kish weight ESS10.40**, but only3contributing histories
and history weight ESS2.19. Native030/028/027 contribute53.30/41.05/5.65% of its
mass. All15frames put HG1 closest to leaving N. Its largest frame contributes
17.45%. Kish ESS tests weight concentration; it is not a measure of independent
time samples, recrossings or proton-state equilibration.

The early half supports this bin (50.9466kcal/mol); the late half has **no
frames** there. Bootstrap support is191/200=95.5%; the qualified interval rule
leaves the interval null. The halves' supported maxima are50.9466 and48.9092
at different bins. The unequal all-accepted-prefix fit gives51.3610, only0.052
above common55ps, but this preserves the same historical rare frames and does
not establish temporal replenishment.

Neighbors are also fragile: s0.3875 has272frames but ESS2.38 and97.11% of mass
from native027; s0.4375 has486frames but ESS3.30, with52.49% from oneframe.
Thus a visually moderate peak-bin ESS does not make the local feature reliable.

There are no exact polyline-corner projections in the peak bin. The right
neighbor contains365corner frames (75.1% of raw occupancy), but only8.35% of
its weight. The existing153-node BGP implementation, using the same frozen
frames/global MBAR weights and lambda56.36835607868901, gives49.4270 at0.4125
versus51.3090 hard; neighboring0.3875/0.4375 values are48.0322/45.9499. The broad
high-free-energy region survives while the sharp shape changes. This is a
coordinate-sensitivity diagnostic, not a replacement PMF or proof that the
maximum is entirely an artifact. Different coordinate densities carry different
geometric measures; no arbitrary Jacobian correction is justified here.

The peak's weight-averaged C–N/C–OG1 distances are1.769/1.880A; HG1–OG1,
HG1–Nalpha and HG1–leavingN are1.552/2.249/1.165A. Its three-CV population is
therefore a specific proton/geometry channel rather than generic uniform path
support. Inspect joint q_acyl/q_act/q_del and existing opposite-start controls
before selecting additional centers. A connected global graph cannot establish
mixing or rule out local support gaps, and one-dimensional centers alone may
not repair hidden proton-state sampling.

Recommendation: retain the ongoing continuation, but do not treat waiting as
the sole remedy or nominate new1D centers from this peak alone. First require
late-time replenishment, both-start joint-state support and reduced history/
frame dominance. If those fail, design a bounded targeted joint-coordinate or
opposite-start supplement with an explicit acceptance gate.

Verification: exact original hard-PMF parity7.11e-15kcal/mol; native-bias MBAR
solution gradient3.18e-11; Ruff check/format passed. No production code changed;
code coverage unmeasured. JSON retains all source-CSV hashes. Diagnostic BGP
uses an existing qualified implementation as a sensitivity on the direct path;
its smoothness parameters are not newly qualified physical sampling parameters.
