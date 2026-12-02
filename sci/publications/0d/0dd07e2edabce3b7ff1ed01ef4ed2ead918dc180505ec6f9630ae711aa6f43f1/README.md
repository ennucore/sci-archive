We predict that Gaia's fourth star catalogue will add at least 30 faint candidates in a field that extends one degree from the centre of the Butterfly Cluster. We expect half of them to lie within about 0.32 degrees of the centre, which would help observers decide where to search for faint cluster stars. The prediction fails if fewer than 30 qualify or if their median angle falls outside 0.23 to 0.43 degrees.

## What changed in the last catalogue

A new candidate passes the brightness, distance and sky-motion limits in the later catalogue and does not pass them in the immediately preceding one. Gaia can measure a star in both releases even if it qualifies in only one. The median angle is the middle distance on the sky from the centre. It divides the new candidates into two equal groups.

Gaia's second catalogue (DR2) selected 142 candidates and its third (DR3) selected 333. Of the 142 DR2 candidates, 104 also passed in DR3 and 38 left the selection, while 229 newly entered the DR3 sample. The new stars had a median angle of 0.321 degrees. The 104 returning stars had a median of 0.356 degrees. The fixed cuts selected more than twice as many stars in DR3 as in DR2. Most additions appeared in the inner part of this one-degree field. Of the 229, 138 lay within 0.40 degrees. That circle occupies about 16% of the search area.

| Historical check | Stars | Median angle from centre |
| --- | ---: | ---: |
| Newly selected in Gaia DR3 | 229 | 0.321 degrees |
| Passed in both Gaia releases | 104 | 0.356 degrees |
| New stars that also passed the infrared check | 182 | 0.318 degrees |
| New stars in eight comparison groups combined | 122 | 0.774 degrees |

The figure shows the fraction of stars inside each angle for the new DR3 candidates (blue), the returning DR2-and-DR3 candidates (orange), and the new stars in eight comparison groups (dashed grey). Read across from one half to find each median. The green band marks the forecast range for the new DR4 stars. See the [figure](files/results/radii.png).

## Select the stars

Messier 6, or NGC 6405, is the Butterfly Cluster. The chosen field has a radius of 1.0 degree around right ascension 265.08 degrees and declination −32.25 degrees. These two angles give a sky position. We use the same centre and the same numerical cuts in each catalogue. The centre and motion are rounded values close to published measurements. [Membership study](https://doi.org/10.1093/mnras/stab118)

- Select stars with a Gaia broad-band magnitude of at least 18 and less than 19.5. Magnitude measures apparent brightness. Larger numbers mean less light.
- Select a parallax within 0.28 milliarcseconds of 2.15 milliarcseconds, including the ends. Parallax is the small annual change in position caused by Earth's orbit. A milliarcsecond is one thousandth of an arcsecond.
- Select proper motion within a circle of radius 0.8 milliarcseconds per year around (−1.36, −5.84). Proper motion is the apparent change in sky position each year. Use the two Gaia motion components as published. Use the square root of the sum of their squared differences from the centre.
- Measure the great-circle angle (the shortest angular distance along the celestial sphere) from the centre at each release's reference epoch (the calendar date to which each catalogue's star positions are referred). Include the boundary at 1.0 degree. Discard rows that lack a required measurement. Make no cut on a catalogued membership probability or measurement error.

The cuts isolate stars moving in roughly the same direction at roughly the same distance. They can admit unrelated stars and miss real cluster members.

## Test for unrelated stars

For each release, move the centre of the motion cut by 3 milliarcseconds per year in eight directions, 45 degrees apart. Keep the sky field, parallax, magnitude and cut widths fixed. Compare each displaced group in DR3 with its own DR2 group. Together the eight DR3 comparison groups contained 134 stars (12 returning from DR2 and 122 additions, between 6 and 38 new stars per group, or 15.25 additions per group on average). The pooled median of the 122 additions is 0.774 degrees. A uniform distribution over the search area would give a median close to 0.707 degrees. The eight groups sample the local field. Counts vary with the direction of the motion offset. They give an approximate check on unrelated stars.

The VISTA telescope measured these stars using infrared images from the ground. We queried its VIRAC2 catalogue at all 467 DR3 positions (333 cluster candidates and 134 comparison-group stars). We used the closest infrared position within 0.5 arcseconds. Of the 229 new candidates, 221 had an infrared counterpart and 182 had compatible infrared motion and parallax. Among the 122 new comparison stars, 110 had a counterpart and 25 passed the same infrared test. The 182 compatible new stars gave a median of 0.318 degrees. The infrared images provide a separate measurement, though VISTA used Gaia DR3 to set its coordinate reference frame. [VIRAC2 paper](https://doi.org/10.1093/mnras/stae2797) · [VVV imaging](https://doi.org/10.18727/archive/67) · [VVVX imaging](https://doi.org/10.18727/archive/68)

For the infrared test, require both reported motion errors to be below 2 milliarcseconds per year. Add 0.35 milliarcseconds per year in quadrature (the square root of the sum of the squares) to each reported error to allow for a spread in stellar motions. Divide each difference from the nominal cluster motion by its enlarged error. Require the length of this two-component vector to be at most 2.5. Require the infrared parallax to be within two enlarged errors of 2.15 milliarcseconds, adding 0.2 milliarcseconds in quadrature to its reported error. Any matched infrared source missing a reported parallax or proper motion fails this check. Apply these same tests about the nominal cluster motion to both the cluster and the comparison groups. The thresholds describe agreement in the two catalogues. They do not measure the probability that a star belongs to the cluster.

## Why use 0.32 degrees for the new stars?

We tested a simple way to predict where a later release would add candidates. Start with stars just outside the old limits. Define a unit-free selection score as the larger of two ratios: the absolute parallax difference divided by 0.28, and the proper-motion distance divided by 0.8. A score of 1 is the selection boundary. In the surrounding region, take scores greater than 1 and at most 2. Subtract one eighth of the combined comparison count at each radius. Find the first angle where the cumulative count after subtraction reaches half of its final value.

| Prior catalogue | Stars just outside the limits | Mean comparison count | Median after subtraction | Next release |
| --- | ---: | ---: | ---: | --- |
| DR2 | 327 | 116.25 | 0.301 degrees | DR3 additions gave 0.321 degrees |
| DR3 | 364 | 142.25 | 0.327 degrees | DR4 will test the forecast |

Across all six outer-score and comparison-offset variants recorded in [the shell table](files/results/shell.csv) (outer score limits 1.5, 2.0 and 2.5; comparison offsets 3 and 4 milliarcseconds per year), the subtracted median ranged from 0.301 to 0.335 degrees in DR2 and from 0.290 to 0.407 degrees in DR3.

Of the 229 new DR3 candidates, 138 (coincidentally the same count as those inside 0.40 degrees) had an earlier ID or a link within 1000 milliarcseconds to a DR2 star with a score greater than 1 and at most 2. Those 138 had a median angle of 0.316 degrees. The remaining 91, including stars without a qualifying earlier match, had a median of 0.321 degrees. The old surrounding region recovered only part of the later group. Both parts had a similar angular distribution. [Origin of the additions](files/results/origins.csv)

The 0.32-degree point forecast combines the last observed value (0.321 degrees) and the nominal DR3 outer-region estimate (0.327 degrees). The 0.23 to 0.43 degree interval is closely aligned with the sampling spread at our minimum count of 30: in 10,000 draws with replacement from the 229 historical additions, samples of size 30 gave median angles from 0.223 to 0.428 degrees for the middle 90% of draws, and 88.8% of draws fell inside 0.23 to 0.43 degrees. If DR4 adds roughly 200 stars rather than 30, pure sampling variation around the median will be about 2.5 times narrower, so the interval mainly provides room for processing shifts between catalogues when the sample is large while remaining calibrated to sampling scatter near 30. It cannot calibrate the chance of a large change in Gaia processing. We developed the cut and range with earlier releases already public.

Within four quarters of the sky field, historical medians ranged from 0.287 to 0.391 degrees. To check alternative cut widths outside the archived link batches, `files/code/reproduce.py` uses a 1-arcsecond nearest-neighbour positional join between DR2 and DR3; on the nominal cuts that join reproduces the exact link-table result (229 new stars, median 0.321 degrees). Under that positional check, narrower and wider motion or parallax cuts gave 0.321 to 0.339 degrees, moving the angle origin by 0.05 degrees in right ascension gave 0.303 to 0.337 degrees with the candidate list held fixed, and limiting the field to 0.75 degrees gave 0.299 degrees. The historical selection is therefore tied to its stated aperture. [Numerical checks](files/results/sensitivity.csv) · [Spatial quarters](files/results/quarters.csv) · [Comparison groups](files/results/controls.csv)

We expect at least 30 new candidates because the DR3 group just outside the limits has about 222 more stars than the mean of its comparison groups (364 versus 142.25). DR2 had a similar excess (327 versus 116.25), and 229 additions appeared in DR3 alongside 38 drop-outs from DR2. These counts do not determine how many stars DR4 will admit. Different brightness measurements, a quality requirement, source splits, unresolved pairs or highly stable old measurements can change the number and location of new stars. The releases also share observations. A result outside the forecast can identify a selection change even if the physical cluster has kept the same shape. The prediction covers only this field and magnitude range. It does not estimate a tidal boundary or a physical membership count.

## Score the prediction with DR4

1. Use the main table `gaiadr4.gaia_source`. Read `source_id`, `ra`, `dec`, `phot_g_mean_mag`, `parallax`, `pmra` and `pmdec`. Apply the cuts above. Each DR4 `source_id` must appear at most once; the official archive table is unique on `source_id`, and the scorer raises an error if a local CSV repeats an ID.
2. The earlier sample is the 333 DR3 source IDs frozen in [the data package](files/results/dr3_selected_ids.csv), which the scorer loads directly and verifies for count and uniqueness. Mark a DR4 candidate as returning if its ID is one of these, or if any row in `gaiadr4.dr3_neighbourhood` links its `source_id` (the DR4 identifier in ESA's Gaia DR4 draft data model, Section 7.3) to one of those `dr3_source_id` values at `angular_distance` of 0 to 1000 milliarcseconds, inclusive. Rows with missing (`NULL`) or negative `angular_distance` are ignored and do not mark a return. A link to any previously selected source takes precedence over any number of links to other sources. This conservative rule handles source splits. It also counts stars with no earlier neighbour as new. The earlier test used `gaiadr3.dr2_neighbourhood`, which named the newer column `dr3_source_id` and the older column `dr2_source_id`, with the same angular limit. [ESA draft table definitions](https://www.cosmos.esa.int/web/gaia/dr4#datamodel)
3. Count the remaining DR4 candidates. Take the ordinary median of their individual angles. For an even count, use the mean of the two middle angles. The forecast passes only if the count is at least 30 and the median is within [0.23, 0.43] degrees. Both endpoints pass. The scorer allows 0.000000000001 degree at closed angular boundaries and the same numerical tolerance on the unit-free selection score. This prevents rounding from excluding an exact boundary. The magnitude and catalogue link limits use direct comparisons. Fewer than 30 is a failed prediction, including zero. If an archive table is missing or a download fails its row-count or column check, the scorer records `"status": "pending"` with `"passed": null` and the error reason in `score.json`, then exits with status code 2.

Run the online score after the release. Only this online database query mode (Table Access Protocol, or TAP) reports an official score. It checks the row count of the field query (365 rows in DR3, far below the 100,000-row synchronous query limit) and each batch of source links against a separate count query, then saves both returned tables (`sources.csv`, `links.csv`), the list of new sources (`new_candidates.csv`) and the outcome (`score.json`). The JSON outcome records `status`, `passed` (or `diagnostic_criteria_met` in local CSV mode), `new_candidates`, `median_radius_deg`, `prior_candidates`, `current_candidates`, and `reason` when `status` is `pending`. The local CSV mode reports a diagnostic result because a local file can omit sources or links.

```sh
python files/code/score_dr4.py --tap https://gea.esac.esa.int/tap-server/tap --out /tmp/m6-dr4-score
```

## Reproduce the historical test

Python 3.12, NumPy, pandas, SciPy and Matplotlib were used for the analysis, and `curl` is required on the `PATH` for online TAP queries. The bundle contains both Gaia field extracts, the published cross-release links, the original infrared catalogue replies and the database queries. Run these commands from the directory that contains this README. Use an output path of your choice.

```sh
python files/code/reproduce.py /tmp/m6-historical-check
python files/code/check_scorer.py
```

The [data record](files/data/SOURCES.md) gives retrieval instructions, credits and limits. From the draft directory, run `sha256sum -c files/SHA256SUMS` to verify the complete set of paper files. The [computed summary](files/results/summary.json) and tables can be read without running the code. The prediction cites campaign `sci:sha256:404569e9df5db33b9681c056a30018f329e3057fc59031338e0c651275f1444e`. [Campaign](https://sciscape.io/p/404569e9df5db33b9681c056a30018f329e3057fc59031338e0c651275f1444e)
