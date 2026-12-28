# One external stellar model

Recorded 26 December 2026 UTC, before accessing either archive of computed stellar data. This is a local analysis plan, with no external preregistration. The earlier profile test, coefficients and limits are fixed in [UNIFIED.md](../../theory/mechanism/UNIFIED.md) at SHA-256 `10a625e76b6646ca493c828ea91b3910e12d5b98a3168d05e98c2f732ed92372`.

## Prospective rule

Use the [Cruz Camacho QLIMR release](https://doi.org/10.5281/zenodo.22103288), published 25 August 2026. Match an output sequence to its tabulated input. Sort the available sequence identifiers lexicographically by POSIX archive path (omit metadata, directories and hidden files). Use the first identifiable physical sequence. If there are multiple conventions for a sequence, use the standard unmodified slow-rotation outputs. Use the tabulated row nearest 1.400 solar masses between the start of the sequence and the first maximum of mass on the neutron-star branch, sorting by increasing central energy density or pressure. Use the first row in a tie. Use the published row itself, without interpolating the responses. Report a missing column or other obstacle instead of selecting for good agreement. Preserve the selection and reasons if a format issue requires clarification.

In step one, extract the model label, central coordinate, mass, radius and static dimensionless quadrupole deformability. Compute the two fixed predictions from that single deformability, with the original decimal coefficients. Record them before examining either rotational output. In step two, read the independently published rotation results. Report signed percentage error as 100 times prediction divided by reference minus 100. Success requires absolute errors below 0.55 and 0.99 for dimensionless inertia and quadrupole respectively. Keep the case even if it misses. Check units, normalization and sign. Never substitute a fitted I–Love–Q output for a directly computed one.

In step three, if the input is available, check the matched equation of state and derive the stellar observables separately. Identify differences in interpolation or low-density treatment. Keep proof of a structural condition for an interpolated law separate from agreement with the external result. A table of theoretical models is not a measurement of a star. A single case cannot establish prevalence, independence of the underlying microphysics or caps valid for the population.

## Archive identifiers

* `qlimr_output.zip`, 290140759 bytes, repository MD5 `9485b1877899d21a63748907ac443863`.
* `qlimr_input.zip`, 31173147 bytes, repository MD5 `dd1c9e379f08d694d4d2477bfa1a91e0`.

The repository lists CC BY 4.0. Preserve author credit, DOI, file paths, original row number, units and transformation details in any excerpt.
