# Endpoint attack-cone diagnostic

Accepted production01 endpoints (5 ps production each). This oxygen-only geometric screen samples 4,032 positions per replica: O–C 2.8–3.5 Å, O–C–O 95–125°, every 5° in azimuth. A clash means d < s × (native Amber Rmin/2 sum); the attacked C is excluded. No atom or water is moved. All possible blockers are included by the 8 Å extraction radius; P6I acyl atoms are classified by residue identity, correcting the extraction's narrower numeric range.

| Replica | Clear sites s=.75/.80/.85 | Nα–C Å | Nα–C–O ° | Nα–OG1–C–O torsion ° |
|---|---:|---:|---:|---:|
| removed_seed01 | 197/65/8 | 3.94 | 113.5 | 78.5 |
| removed_seed02 | 244/86/12 | 3.88 | 125.0 | 105.0 |
| retained_seed01 | 31/2/0 | 3.45 | 118.1 | 93.0 |
| retained_seed02 | 0/0/0 | 3.95 | 125.8 | 107.0 |

The removed-product endpoints have small geometrically clear sectors despite zero observed attacking waters. Retained seed01 is marginal and sensitive to the hard-sphere tolerance; retained seed02 remains blocked even at s=.75. Dominant obstructions are the acyl chain (P6I C3/C4/C5), catalytic Thr N/CG2 and Asn backbone O; the named leading blockers are movable. Product removal is not sufficient to hydrate the attack cone within the observed 5 ps. Different local conformations may contribute, so this endpoint comparison does not isolate product occlusion or establish an energetic preference.

The diagnostic does not orient water hydrogens, test connected entry paths, relax atoms, measure hydration free energy or demonstrate an Nα/Asp proton relay. Continue the unchanged authorized 25 ps comparison before selecting a new chemistry or steering protocol. Exact atom IDs, native radii, contact shortfalls and sensitivity results are in attack_cone.json; source-coordinate hashes are in cone_endpoint_inputs_retry01.json.
