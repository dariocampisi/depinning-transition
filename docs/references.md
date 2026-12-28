# Reading guide for the simulations

The first two entries are enough to start. Links lead to open manuscripts or journal records. The implementation uses its own interpolation and normalization, so the papers supply benchmarks for scaling, not values to hard-code for the threshold.

## Implementing the line

1. **Ferrero, Bustingorry, Kolton & Rosso (2013)**. [Numerical approaches on driven elastic interfaces in random media](https://arxiv.org/abs/1304.0119) · [Journal](https://doi.org/10.1016/j.crhy.2013.08.002). Start with the model and Fig. 1. Sections 2 and 4 connect transport and geometry to algorithms. A final pinned shape after a quench is generally metastable. It need not minimize the energy globally.
2. **Ferrero, Bustingorry & Kolton (2013)**. [Nonsteady relaxation and critical exponents at the depinning transition](https://arxiv.org/abs/1211.7275) · [Journal](https://doi.org/10.1103/PhysRevE.87.032122) · **[Erratum](https://doi.org/10.1103/PhysRevE.87.069901)**. Sections II–III define the model, observables and integration scheme. Figs. 3–4 show relaxation and spectral collapse. Table I compares four disorder prescriptions. Eq. (17) and Figs. 7–8 expose long crossovers. The erratum corrects the correlator argument and exponent signs, especially Eqs. (13) and (25). From a flat start at criticality, width grows while speed decays. Their random-field case uses piecewise constant forces. Our continuous piecewise linear force is a different microscopic model.
3. **Caballero et al. (2020)**. [From bulk descriptions to emergent interfaces](https://arxiv.org/abs/2006.15130). How projecting a two-dimensional Ginzburg–Landau wall onto a displacement yields an elastic line. Useful for the origin of the line tension and disorder correlation length. The projection loses overhangs and independent variations in the wall profile.
4. **Wiese (2022)**. [Theory and experiments for disordered elastic manifolds, depinning, avalanches, and sandpiles](https://arxiv.org/abs/2102.01215) · [Journal](https://doi.org/10.1088/1361-6633/ac4648). Broad reference for the distinction between disorder in potential and force, depinning, monotone dynamics and avalanche protocols. Optional background.

## Estimating critical behaviour

5. **Kolton, Rosso, Albano & Giamarchi (2006)**. [Short-time relaxation of a driven elastic string in a random medium](https://arxiv.org/abs/cond-mat/0608386). Why a flat preparation and a growing correlated length let us study the approach to pinning. Use with [2] for corrections to scaling.
6. **Kolton, Bustingorry, Ferrero & Rosso (2013)**. [Uniqueness of the thermodynamic limit for driven disordered elastic interfaces](https://arxiv.org/abs/1308.4329). Finite-sample bias and threshold fluctuations when the landscape repeats vertically. The scaling family with transverse period proportional to longitudinal size raised to the roughness exponent is specific to that periodic geometry.
7. **Guyonnet, Agoritsas, Paruch & Bustingorry**. [Statistics of roughness for fluctuating interfaces](https://arxiv.org/abs/1904.11726) and [related numerical study](https://arxiv.org/abs/2107.09517). Compare estimators and sample-to-sample variability. In a superrough interface the local roughness exponent can saturate at one, even when the global exponent is larger.

## Separate experiments

8. **Rosso, Le Doussal & Wiese (2009)**. [Avalanche-size distribution at the depinning transition](https://arxiv.org/abs/0904.1123). Quasistatic spring pull, jumps between pinned states and the moment scale for avalanche sizes. Use several spring stiffnesses to resolve the cutoff.
9. **[Thermal rounding exponent of the depinning transition of an elastic string in a random medium](https://arxiv.org/abs/1204.0772)**. Thermal rounding near the sample threshold. Activated creep far below it requires a different time budget.
