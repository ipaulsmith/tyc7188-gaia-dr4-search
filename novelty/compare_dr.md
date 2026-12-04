| Star | Release | Source id | Parallax, mas | μα*, mas/yr | μδ, mas/yr | RUWE | Astrometric solution | Multiplicity flags |
|---|---|---|---|---|---|---|---|---|
| A | DR2 | 5448465052074161792 | 16.292 ± 0.184 | -98.218 | 37.908 |  | single star |  |
| A | DR3 | 5448465052078103040 | 18.056 ± 0.192 | -101.165 | 34.494 | 10.16 | single star, 6 parameters | non_single_star=0; ipd_frac_multi_peak=0 %; duplicated_source=true; RV ±, p(χ²)= |
| A | DR4 | 5448465052078103040 | 17.668 ± 0.031 | -102.247 | 33.416 |  | nss_multiple_orbits | ipd_frac_multi_peak=0 %; RV 14.41±0.41 (nss_two_body_orbit) |
| B | DR2 | 5448465052074161664 | 17.628 ± 0.125 | -94.358 | 28.393 |  | single star |  |
| B | DR3 | 5448465052074161664 | 17.673 ± 0.056 | -94.502 | 28.225 | 1.33 | single star, 6 parameters | non_single_star=0; ipd_frac_multi_peak=11 %; duplicated_source=false; RV ±, p(χ²)= |
| B | DR4 | 5448465052078627584 | 17.732 ± 0.037 | -94.585 | 28.039 | 2.76 | all_source_astrometry | ipd_frac_multi_peak=8 %; RV 15.13±1.93 (all_source_rvs) |
| C | DR2 | 5448465189516230016 | 14.987 ± 0.210 | -106.951 | 34.479 |  | single star |  |
| C | DR3 | 5448465189517057024 | 15.944 ± 0.167 | -104.160 | 34.603 | 3.77 | single star, 6 parameters | non_single_star=0; ipd_frac_multi_peak=72 %; duplicated_source=false; RV 14.60±1.34, p(χ²)=9.227841E-12 |
| C | DR4 | 5448465189517583360 | 17.680 ± 0.098 | -103.548 | 34.911 |  | nss_multiple_orbits | ipd_frac_multi_peak=0 %; RV 14.99±0.54 (all_source_rvs) |
| D | DR2 | none | | | | | no source | |
| D | DR3 | none | | | | | no source | |
| D | DR4 | 5448465189517583232 | 17.657 ± 0.136 | -91.857 | 23.556 | 10.75 | all_source_astrometry | ipd_frac_multi_peak=55 %; RV ± () |

Parallax difference A minus C (errors added without correlations):

- DR2: +1.306 ± 0.279 mas, that is +4.7 σ
- DR3: +2.112 ± 0.254 mas, that is +8.3 σ
- DR4: -0.012 ± 0.103 mas, that is -0.1 σ

Proper-motion shift DR4 minus DR3 (mas/yr), in units of the DR3 error:

- A: Δμα* -1.08 (-7.8 σ), Δμδ -1.08 (-7.2 σ)
- B: Δμα* -0.08 (-1.9 σ), Δμδ -0.19 (-4.2 σ)
- C: Δμα* +0.61 (+5.0 σ), Δμδ +0.31 (+2.3 σ)

- DR4, single-star solutions from all_source_astrometry (without orbits): +0.697 ± 0.175 mas, that is +4.0 σ

All DR4 solutions for these source ids (`all_source_astrometry`):

| Source id | solution_id | Parallax | μα* | μδ | RUWE | astrometric_params | source_ids_sharing_transits |
|---|---|---|---|---|---|---|---|
| 5448465189517583232 | 1636464728270176265 | 17.657 ± 0.136 | -91.857 | 23.556 | 10.75 | 95 | (5448465189517583360) |
| 5448465052078103040 | 1636464728270176265 | 17.588 ± 0.150 | -101.858 | 33.221 | 10.51 | 95 |  |
| 5448465189517583360 | 1636464728270176265 | 16.890 ± 0.091 | -103.707 | 34.760 | 8.14 | 95 | (5448465189517583232) |
| 5448465052078627584 | 1636464728270176265 | 17.732 ± 0.037 | -94.585 | 28.039 | 2.76 | 95 | (5448465052078627456) |

The pair in `nss_resolved_pair` of DR4:

- source_id=5448465189517583360; source_id_secondary=5448465189517583232; solution_type=DiverseJerk; parallax=16.94798914440021; parallax_error=0.22687514; pmra_primary=-103.71341576682565; pmra_primary_error=0.101956144; pmdec_primary=34.80469879010733; pmdec_primary_error=0.13640484; pmra_diff=11.971753; pmra_diff_error=0.16610934; pmdec_diff=-11.068689; pmdec_diff_error=0.21007745; pmra_barycentre=-81.05562426261196; pmdec_barycentre=13.856048626485997; separation=431.00693; separation_au=25.43115410299601; parallax_significance=74.70183202444399
- source_id=5448465052078103040; source_id_secondary=5448465052078627584; solution_type=DiverseJerk; parallax=18.1211218007702; parallax_error=0.19684896; pmra_primary=-102.25866924482006; pmra_primary_error=0.09993295; pmdec_primary=32.9196556101459; pmdec_primary_error=0.115045935; pmra_diff=7.5894504; pmra_diff_error=0.6021903; pmdec_diff=-4.958427; pmdec_diff_error=0.65797323; pmra_barycentre=-94.08703285522412; pmdec_barycentre=27.58086786789213; separation=1917.1565; separation_au=105.79678631758878; parallax_significance=92.0559689378339
