
Held-out knockdowns, Replogle K562 essential, common support (n = {d[n_perturbations]}). Mean [{study[ci_pct]}% CI]; raw_r is the usual headline, pspec_r subtracts the average effect first.

{t[models]}

Pre-registered comparisons (paired bootstrap over held-out perturbations, Holm-corrected):

{t[cmp]}

The same comparisons over all {da[n_perturbations]:,} knockdowns (registered secondary set). B2 cannot represent {P[n_out_of_panel]} of the targets and falls back to the train mean there, which affects C2, C3 and C6:

{t[cmp_all]}

- **H1 {w[H1]}:** the train mean scores raw_r {d[B1_raw_r][mean]:.3f} while knowing nothing about the gene, but the best learned model beats it by {c[C1][obs]:.3f}, more than the registered margin of {study[h1_margin]}.
- **H2 {w[H2]}:** ridge-linear has specific skill, at {d[frac_of_noise_ceiling_pspec][B2]:.0%} of the noise ceiling.
- **H3 {w[H3]}:** an MLP without a prior adds nothing over ridge-linear on common support.
- **H4a and H4b {w[H4a]}:** the GO graph helps, and its gene labels are what helps. A plain average over GO neighbours scores at least as high as the GNN. An exploratory refit with a higher epoch cap does not change that.
- **Replication on Norman (CRISPRa) is fragile.** See the write-up, including deviations and limitations.

![Headline and perturbation-specific scores](reports/figures/fig2_headline_{primary}.png)

Full write-up: [reports/writeup.md](reports/writeup.md). Pre-registration: [reports/preregistration.md](reports/preregistration.md). Decision log: [docs/DECISIONS.md](docs/DECISIONS.md).

