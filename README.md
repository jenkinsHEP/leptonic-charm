# leptonic-charm

Phenomenology of leptonic and radiative leptonic charm decays, including
$D_s\to\ell\nu(\gamma)$ and $D^+\to\ell\nu(\gamma)$ with $\ell=\tau,\mu$.

## Requirements

[Wolfram Language](https://www.wolfram.com/mathematica/) / `wolframscript`.

## Inputs

- `inputs/constants.json` — PDG / FLAG / CKM / other constants (see notes there)
- `inputs/form_factors/` — published lattice radiative form-factor tables

## Form-factor fits

Fit lattice radiative $F_A$, $F_V$ for $D^+$ and $D_s$ to BCL
$z$-expansions:

```bash
wolframscript -script scripts/fit_ff.wl
```

Or open the script in Mathematica and evaluate. Fit options live in the
`meson` association in the Run section at the bottom of the file:

- pole type — `none` / `simple` / `blaschke`
- truncation order $N$
- $dF/dz=0$ at $z=-1$ (`dFdz0`) — `True` / `False`
- $t_0$ in the $z(q^2;t_+,t_0)$ map:
  - `opt` — $z(0)=-z(M^2)$ (optimal for the physical $q^2$ interval)
  - `zero_pole` — $z(0)=-z(M_p^2)$ (often better for residue extraction)
  - `pole` — $t_0=M_p^2$ (pole at $z=0$)
  - or a custom symmetrized pair $\{q_a^2,q_b^2\}$ with $z(q_a^2)=-z(q_b^2)$
