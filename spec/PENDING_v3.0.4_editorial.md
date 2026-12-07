# Pending editorial items for v3.0.4 (after the formal V6 decision)

The specification is frozen inside results/v6_formal_freeze.json; editing it before the V6 gate has
decided would make the gate refuse. These consistency items wait until the gate output is saved.

1. V1 row of the validation table still says Dirichlet limit at Pi = 10^4; the v3.0.2 amendment
   judges it by 1/Pi convergence with Pi = 10^4 and 10^5 both reported. Align the row.
2. V2 pass criterion: state the high-Bi collapse loss (3 < Bi <= 100 reported jointly with l_D)
   explicitly in the main criterion, as in the v3.0.2 amendment row.
3. Fig. 4 series: one seed per arm and mode shows the phenotypes qualitatively, not their frequency;
   frequency, if wanted, needs several seeds (exploratory).
4. V10 is planar and support-front only; repeat it for the integrated spherical model.
