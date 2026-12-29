#!/usr/bin/env python3
"""Write the analytic fixtures: canonical tables whose metric values are known in closed form.

fixtures/analytic/<name>/{observations,tracks,subjects,events}.csv, acquisition.json, expected.json
Every expected value is derived by hand in the comments below, not computed by any implementation.
"""
import csv, json, os
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OBS = ['dataset_id', 'subject_id', 'unit_id', 'track_id', 'role', 'frame', 'x', 'y', 'data_kind']


def write(name, tracks, events, expected, note, groups=None, physics=None, declared=None):
    d = os.path.join(HERE, 'fixtures', 'analytic', name)
    os.makedirs(d, exist_ok=True)
    rows, trows = [], []
    for t in tracks:
        trows.append(dict(dataset_id=name, track_id=t['id'], unit_id=t.get('unit', ''), subject_id=t.get('subject', 'S1'), role=t['role'], scope=t['scope'], label_original=t['id']))
        for f, p in t['pos'].items():
            rows.append(dict(dataset_id=name, subject_id=t.get('subject', 'S1'), unit_id=t.get('unit', ''), track_id=t['id'], role=t['role'], frame=f, **dict(zip('xyz', p)), data_kind='in_silico'))
    space = 'z' in rows[0]
    for fn, cols, data in (('observations.csv', [*OBS[:8], 'z', OBS[8]] if space else OBS, rows), ('tracks.csv', ['dataset_id', 'track_id', 'unit_id', 'subject_id', 'role', 'scope', 'label_original'], trows),
                           ('subjects.csv', ['dataset_id', 'subject_id', 'group'], [dict(dataset_id=name, subject_id=k, group=v) for k, v in (groups or {'S1': 'G'}).items()]),
                           ('events.csv', ['dataset_id', 'event_id', 'name', 'scope', 'scope_id', 'frame', 'reference_track_id', 'boundary_policy'], events)):
        with open(os.path.join(d, fn), 'w', newline='', encoding='utf-8') as fh:
            w = csv.DictWriter(fh, fieldnames=cols); w.writeheader(); w.writerows(data)
    json.dump(dict(dataset_id=name, frame_interval=1.0, time_unit='min', length_unit='um', n_dim=3 if space else 2, axis_orientation='y_up', **({'z_orientation': 'into_sample'} if space else {}),
                   tracking_method='synthetic', causal_use='conformance fixture with analytic values', note=note, **({'physics': physics} if physics else {}), **({'declared': declared} if declared else {})),
              open(os.path.join(d, 'acquisition.json'), 'w', encoding='utf-8', newline='\n'), indent=1)
    json.dump(expected, open(os.path.join(d, 'expected.json'), 'w', encoding='utf-8', newline='\n'), indent=1)


def E(track, epoch, ref, **vals):
    return [dict(track_id=track, epoch=epoch, reference=ref, metric=k.replace('__', '.'), value=v) for k, v in vals.items()]


s2 = 2 ** 0.5
# ---- A. straight outward: tip at (1+i, 0), i = 0..5; soma at the origin. Five steps of length 1 along +x.
A = [dict(id='A_soma', role='reference:soma', scope='unit', unit='U1', pos={f: (0.0, 0.0) for f in range(1, 7)}),
     dict(id='A_tip', role='tip', scope='track', unit='U1', pos={f: (float(f), 0.0) for f in range(1, 7)})]
expA = (E('A_tip', 'all', '', n2__path_length=5.0, n2__net_displacement=5.0, n2__global_velocity=1.0, n2__straightness=1.0, n2__amplitude=5.0,
          n3__mean_speed=1.0, n3__median_speed=1.0, n3__speed_cv=0.0, n3__pause_fraction=0.0, n0__gap_fraction=0.0)
        + E('A_tip', 'all', 'soma', n4__radial_persistence=1.0, n4__zero_rate_fraction=0.0, n4__growth_velocity=1.0,
            n6__approach_rate=-1.0, n6__chemotactic_index=-1.0, n6__taxis_index=-1.0, n15__increment_autocorrelation=None))
#   radius of gyration of x = 1..6: sqrt(mean((x - 3.5)^2)) = sqrt(17.5/6)
expA += E('A_tip', 'all', '', n2__radius_of_gyration=(17.5 / 6) ** 0.5)

# ---- B. quarter turns on a circle of radius 2 about the soma: (2,0),(0,2),(-2,0),(0,-2),(2,0).
#   every step has length 2*sqrt(2); the range stays 2 (range rate exactly 0); each turn is +pi/2;
#   centroid (0.4, 0): mean squared distance to it = 19.2/5 = 3.84, so the radius of gyration is sqrt(3.84);
#   tangential rate = cross(e_r, u) = 2 (counter-clockwise, y up); directional cosine = dot(u, q-p)/(|u| d) = 4/(2*sqrt(2)*2) = 1/sqrt(2).
B = [dict(id='B_soma', role='reference:soma', scope='unit', unit='U1', pos={f: (0.0, 0.0) for f in range(1, 6)}),
     dict(id='B_tip', role='tip', scope='track', unit='U1', pos={1: (2.0, 0.0), 2: (0.0, 2.0), 3: (-2.0, 0.0), 4: (0.0, -2.0), 5: (2.0, 0.0)})]
expB = (E('B_tip', 'all', '', n2__path_length=8 * s2, n2__net_displacement=0.0, n2__global_velocity=0.0, n2__straightness=0.0, n2__amplitude=4.0,
          n2__radius_of_gyration=3.84 ** 0.5, n3__mean_speed=2 * s2, n3__speed_cv=0.0, n3__pause_fraction=0.0)
        + E('B_tip', 'all', 'soma', n4__zero_rate_fraction=1.0, n4__radial_persistence=1.0, n6__approach_rate=0.0, n6__taxis_index=1 / s2, n6__chemotactic_index=0.0))

# ---- C. a gap: frames 1,2,3,5,6 at x = 0,1,2,4,5. Steps exist for 1->2, 2->3, 5->6 only (three steps of length 1).
#   path length 3 (a lower bound), net displacement 5, duration 5; ratios that need the whole path are missing (gap_policy).
C = [dict(id='C_tip', role='tip', scope='track', unit='U1', pos={1: (0.0, 0.0), 2: (1.0, 0.0), 3: (2.0, 0.0), 5: (4.0, 0.0), 6: (5.0, 0.0)})]
expC = E('C_tip', 'all', '', n2__path_length=3.0, n2__net_displacement=5.0, n2__global_velocity=1.0, n2__straightness=None, n3__mean_speed=1.0,
         n3__pause_fraction=0.0, n0__gap_fraction=1 / 6)

# ---- D. an event: soma at the origin for frames 1..6; lesion at (10,0) from frame 4; tip at (1+f, 0) for f = 1..6.
#   baseline frames 1..3: steps 1->2, 2->3. The step 3->4 crosses the event and belongs to neither epoch.
#   post frames 4..6: steps 4->5, 5->6. Range to lesion 5, 4, 3: range rate -1, approach rate +1, directional cosine +1;
#   chemotactic index = (5 - 3)/2 = 1. Range to soma grows by 1: approach to soma -1.
D = [dict(id='D_soma', role='reference:soma', scope='unit', unit='U1', pos={f: (0.0, 0.0) for f in range(1, 7)}),
     dict(id='D_lesion', role='reference:lesion', scope='subject', unit='', pos={f: (10.0, 0.0) for f in range(4, 7)}),
     dict(id='D_tip', role='tip', scope='track', unit='U1', pos={f: (1.0 + f, 0.0) for f in range(1, 7)})]
evD = [dict(dataset_id='event', event_id='E1', name='lesion', scope='subject', scope_id='S1', frame=4, reference_track_id='D_lesion', boundary_policy='exclude_crossing_step')]
expD = (E('D_tip', 'baseline', '', n2__path_length=2.0, n3__mean_speed=1.0) + E('D_tip', 'post', '', n2__path_length=2.0, n3__mean_speed=1.0)
        + E('D_tip', 'baseline', 'soma', n6__approach_rate=-1.0) + E('D_tip', 'post', 'soma', n6__approach_rate=-1.0, n6__taxis_index=-1.0)
        + E('D_tip', 'post', 'lesion', n6__approach_rate=1.0, n6__taxis_index=1.0, n6__chemotactic_index=1.0, n4__growth_velocity=None, n4__shrink_velocity=1.0,
            n4__radial_persistence=1.0))

# ---- F. zeros and classes: tip on the x axis at 1,2,2,1,1,3; soma at the origin.
#   range rates +1, 0, -1, 0, +2: classes outward, zero, inward, zero, outward.
#   zero-rate fraction 2/5; every consecutive pair differs, so radial persistence 0; growth velocity (1+2)/2; shrink velocity 1;
#   speeds 1,0,1,0,2: mean 0.8, median 1, pause fraction 2/5; sample SD = sqrt(0.7), CV = sqrt(0.7)/0.8.
#   sign test on +,-,+ : two-sided exact p = 1. Lag-1 autocorrelation = 0.24/5.2.
F = [dict(id='F_soma', role='reference:soma', scope='unit', unit='U1', pos={f: (0.0, 0.0) for f in range(1, 7)}),
     dict(id='F_tip', role='tip', scope='track', unit='U1', pos={1: (1.0, 0.0), 2: (2.0, 0.0), 3: (2.0, 0.0), 4: (1.0, 0.0), 5: (1.0, 0.0), 6: (3.0, 0.0)})]
expF = (E('F_tip', 'all', '', n3__mean_speed=0.8, n3__median_speed=1.0, n3__pause_fraction=0.4, n3__speed_cv=0.7 ** 0.5 / 0.8, n2__path_length=4.0, n2__net_displacement=2.0)
        + E('F_tip', 'all', 'soma', n4__zero_rate_fraction=0.4, n4__radial_persistence=0.0, n4__growth_velocity=1.5, n4__shrink_velocity=1.0,
            n6__approach_rate=-0.4, n15__sign_test_drift=1.0, n15__increment_autocorrelation=0.24 / 5.2))

# ============================== hand-derived values of the further metrics ==============================
# A. Collinear points: hull area 0, hull perimeter twice the segment (10). One run of five moving steps. MSD(k) = k^2, so the anomalous
#    exponent is 2. Headings all 0: resultant length 1. Range 1..6: six maxima records (start counted), one minimum record;
#    expected for a symmetric walk of 5 steps = 2 * 11 * C(10,5) / 4^5 = 5.4140625.
expA += (E('A_tip', 'all', '', n2__tortuosity=1.0, n2__convex_hull_area=0.0, n2__convex_hull_perimeter=10.0, n3__fano_factor=0.0, n3__duty_cycle=1.0,
           n3__run_durations__mean=5.0, n3__pause_durations__mean=None, n3__time_irreversibility=None, n5__drift_velocity=1.0, n5__msd__lag1=1.0,
           n5__anomalous_exponent=2.0, n5__velocity_autocorrelation__lag1=1.0, n5__turning_angle_distribution__mean_cosine=1.0,
           n5__non_gaussian_parameter=None, n16__rotational_isotropy__resultant_length=1.0, n16__mirror_asymmetry=None)
         + E('A_tip', 'all', 'soma', n2__outreach_ratio=6 / 3.5, n4__state_occupancy__outward=1.0, n4__state_occupancy__inward=0.0, n4__catastrophe_frequency=0.0,
             n4__rescue_frequency=None, n4__dwell_time_distribution__mean_outward=5.0, n4__dwell_time_distribution__mean_zero=None, n4__entropy_rate=0.0,
             n4__cycle_flux=0.0, n6__forward_migration_index=-1.0, n6__orthokinesis_index=0.0, n15__record_count=7.0, n15__record_asymmetry=-5.0,
             n15__record_count__expected_continuous=5.4140625, n15__arcsine_occupation=1.0, n15__time_of_maximum=1.0, n15__sign_runs_test__z=None,
             n15__maximum_excursion=5.0, n16__angular_momentum=0.0, n16__winding_number=0.0, n16__signed_swept_area=0.0, n16__handedness_index=None))
# B. Hull = square of diagonal 4: area 8, perimeter 8*sqrt(2). Consecutive steps are perpendicular: velocity autocorrelation 0, mean cosine
#    of turning 0. Steps (-2,2),(-2,-2),(2,-2),(2,2): zero mean, r^2 = 8 each, so the non-Gaussian parameter is 64/(2*64) - 1 = -1/2.
#    MSD at lags 1..4 = 8, 16, 8, 0: the exponent is not defined. One counter-clockwise turn (y up): winding 1, swept area 8,
#    angular momentum cross(p, u) = 4 per step, handedness +1. The range never changes: one record of each kind.
expB += (E('B_tip', 'all', '', n2__tortuosity=None, n2__convex_hull_area=8.0, n2__convex_hull_perimeter=8 * s2, n3__fano_factor=0.0, n3__duty_cycle=1.0,
           n3__run_durations__mean=4.0, n5__drift_velocity=0.0, n5__msd__lag1=8.0, n5__anomalous_exponent=None, n5__velocity_autocorrelation__lag1=0.0,
           n5__turning_angle_distribution__mean_cosine=0.0, n5__non_gaussian_parameter=-0.5, n16__rotational_isotropy__resultant_length=0.0, n16__mirror_asymmetry=None)
         + E('B_tip', 'all', 'soma', n2__outreach_ratio=1.0, n4__state_occupancy__outward=0.0, n4__state_occupancy__inward=0.0, n4__catastrophe_frequency=None,
             n4__dwell_time_distribution__mean_zero=4.0, n4__entropy_rate=0.0, n4__cycle_flux=0.0, n6__forward_migration_index=0.0, n6__orthokinesis_index=None,
             n15__record_count=2.0, n15__record_asymmetry=0.0, n15__record_count__expected_continuous=4.921875, n15__arcsine_occupation=0.0, n15__time_of_maximum=0.0,
             n15__maximum_excursion=None, n16__angular_momentum=4.0, n16__winding_number=1.0, n16__signed_swept_area=8.0, n16__handedness_index=1.0))
# D. Two references (anchor soma, target lesion), post epoch: soma-relative step (1,0) on the axis (1,0): axis velocity 1, off-axis rate 0;
#    the range to the soma grows by 1 while the range to the lesion falls by 1: tug-of-war index 0.
expD += E('D_tip', 'post', 'soma>lesion', n6__axis_projected_velocity=1.0, n6__off_axis_rate=0.0, n6__tug_of_war_index=0.0)
# F. Step lengths 1,0,1,0,2: Fano factor 0.7/0.8; three moving runs of one step and two pauses of one step. Differences of speed -1,+1,-1,+2:
#    mean cube 1.75, mean square 1.75, irreversibility 1/sqrt(1.75). Mean step 0.4 along x. Classes O,Z,I,Z,O: one catastrophe in two outward
#    minutes (0.5 per min), one rescue in one inward minute (1 per min); every dwell is one step. Pairs O>Z, Z>I, I>Z, Z>O: entropy rate
#    = (2/4) * 1 bit = 0.5; no net cycle flux. Range 1,2,2,1,1,3: maxima records 3, minima records 1. Runs test on +,-,+: r = 3, mean 7/3,
#    variance 2/9, z = sqrt(2). Maximum excursion 2 over rms increment sqrt(1.2). Forward migration index toward the soma: -(1+0-1+0+2)/4.
#    Speed against range at step start: slope -0.6/1.2 = -0.5.
expF += (E('F_tip', 'all', '', n2__convex_hull_area=0.0, n2__convex_hull_perimeter=4.0, n3__fano_factor=0.7 / 0.8, n3__duty_cycle=0.6, n3__run_durations__mean=1.0,
           n3__pause_durations__mean=1.0, n3__time_irreversibility=1 / 1.75 ** 0.5, n5__drift_velocity=0.4, n5__msd__lag1=1.2, n5__velocity_autocorrelation__lag1=0.0,
           n5__turning_angle_distribution__mean_cosine=None)
         + E('F_tip', 'all', 'soma', n2__outreach_ratio=1.8, n4__state_occupancy__outward=0.4, n4__state_occupancy__inward=0.2, n4__catastrophe_frequency=0.5,
             n4__rescue_frequency=1.0, n4__dwell_time_distribution__mean_outward=1.0, n4__dwell_time_distribution__mean_zero=1.0, n4__dwell_time_distribution__mean_inward=1.0,
             n4__entropy_rate=0.5, n4__cycle_flux=0.0, n6__forward_migration_index=-0.5, n6__orthokinesis_index=-0.5, n15__record_count=4.0, n15__record_asymmetry=-2.0,
             n15__record_count__expected_continuous=5.4140625, n15__arcsine_occupation=0.6, n15__time_of_maximum=1.0, n15__sign_runs_test__z=2 ** 0.5,
             n15__maximum_excursion=2 / 1.2 ** 0.5))

# ============================== further track metrics, and metrics of a unit ==============================
import math as _m
_S = lambda n: sum(k ** -0.5 for k in range(1, n + 1))                      # sum of k^-1/2
_SS = lambda n: sum(1 / (i * j) ** 0.5 for i in range(1, n + 1) for j in range(1, n - i + 1))
_per = lambda sig, n: (2 * _m.pi) ** 0.5 * sig * _S(n)                      # expected hull perimeter of n Gaussian steps
_area = lambda sig, n: sig ** 2 / 2 * _SS(n)                                # expected hull area
# A. Classes all outward: the only transition is outward to outward. Events every frame: intervals 1,1,1,1, perfectly regular, burstiness -1.
#    Three triples of equal speeds: one ordinal pattern, permutation entropy 0. Per-axis step variance 1/2; five steps; collinear hull (area 0).
expA += (E('A_tip', 'all', '', n2__sinuosity=None, n3__burstiness=-1.0, n3__memory_coefficient=None, n3__autocorrelation_time=None, n3__permutation_entropy=0.0,
           n15__hull_perimeter_ratio=10.0 / _per(0.5 ** 0.5, 5), n15__hull_area_ratio=0.0)
         + E('A_tip', 'all', 'soma', n4__transition_matrix__outward_to_outward=1.0, n4__transition_matrix__outward_to_zero=0.0, n4__transition_matrix__zero_to_zero=None,
             n6__klinokinesis_index=None, n6__commitment_time=None, n20__peclet_number=None))
# B. Steps of length 2*sqrt(2), no spread, mean cosine of turning 0: sinuosity 2/sqrt(2*sqrt(2)) = 2^(1/4). Per-axis step variance 4; four steps.
expB += (E('B_tip', 'all', '', n2__sinuosity=2 ** 0.25, n3__burstiness=-1.0, n3__permutation_entropy=0.0, n3__autocorrelation_time=None,
           n15__hull_perimeter_ratio=8 * s2 / _per(2.0, 4), n15__hull_area_ratio=8.0 / _area(2.0, 4))
         + E('B_tip', 'all', 'soma', n4__transition_matrix__zero_to_zero=1.0, n4__transition_matrix__zero_to_outward=0.0, n6__klinokinesis_index=None,
             n6__commitment_time=None, n20__peclet_number=None))
# D. Post epoch, lesion: approach 1 per step over two steps; half of the total approach (1) is reached at the end of the first step,
#    one minute after the start of the epoch.
expD += E('D_tip', 'post', 'lesion', n6__commitment_time=1.0, n20__peclet_number=None)
# F. Pairs O>Z, Z>I, I>Z, Z>O. Moving steps start at frames 1, 3, 5: intervals 2, 2, burstiness -1. Speeds 1,0,1,0,2: lag-1 autocovariance
#    negative, so the autocorrelation time is 0. Triples (1,0,1), (0,1,0), (1,0,2): patterns (1,0,2) twice and (0,2,1) once.
#    Range rates 1,0,-1,0,2: mean 0.4, sample variance 1.3, radial diffusivity 0.65; mean range 10/6: Peclet 0.4*(10/6)/0.65.
_pe = -(2 / 3 * _m.log(2 / 3) + 1 / 3 * _m.log(1 / 3)) / _m.log(6)
expF += (E('F_tip', 'all', '', n2__sinuosity=None, n3__burstiness=-1.0, n3__memory_coefficient=None, n3__autocorrelation_time=0.0, n3__permutation_entropy=_pe,
           n15__hull_perimeter_ratio=4.0 / _per(0.6 ** 0.5, 5), n15__hull_area_ratio=0.0)
         + E('F_tip', 'all', 'soma', n4__transition_matrix__outward_to_zero=1.0, n4__transition_matrix__zero_to_inward=0.5, n4__transition_matrix__zero_to_outward=0.5,
             n4__transition_matrix__inward_to_zero=1.0, n4__transition_matrix__zero_to_zero=0.0, n6__klinokinesis_index=None, n6__commitment_time=None,
             n20__peclet_number=0.4 * (10 / 6) / 0.65))
# G. A unit with two tips on opposite sides of a fixed soma. T1 at x = 1,2,4,5,7 (range rates +1,+2,+1,+2); T2 at x = -7,-6,-4,-3,-1
#    (range rates -1,-2,-1,-2). Both move at every step: 2 active tips. Polarity |x1 + x2| / (|x1| + |x2|) = 6/8, 4/8, 0, 2/8, 6/8: mean 0.45.
#    Opposite directions: polarisation order 0, angular coverage 1/2. Range rates exactly opposite: correlation -1, and the sum is constant,
#    so the compensation ratio is 0. One tip always outward, the other always inward: agreement 0, chance agreement 0, synchrony 0.
#    The soma does not move: coupling 0. Both tips present from the first to the last frame: no births, no deaths.
G = [dict(id='G_soma', role='reference:soma', scope='unit', unit='U1', pos={f: (0.0, 0.0) for f in range(1, 6)}),
     dict(id='G_T1', role='tip', scope='track', unit='U1', pos={f: (x, 0.0) for f, x in zip(range(1, 6), (1.0, 2.0, 4.0, 5.0, 7.0))}),
     dict(id='G_T2', role='tip', scope='track', unit='U1', pos={f: (x, 0.0) for f, x in zip(range(1, 6), (-7.0, -6.0, -4.0, -3.0, -1.0))})]
def EU(unit, epoch, ref, **vals):
    return [dict(unit_id=unit, epoch=epoch, reference=ref, metric=k.replace('__', '.'), value=v) for k, v in vals.items()]
expG = (EU('U1', 'all', '', n9__active_protrusion_count=2.0, n9__protrusion_birth_rate=0.0, n9__protrusion_death_rate=0.0)
        + EU('U1', 'all', 'soma', n9__polarity_vector=0.45, n9__polarization_order=0.0, n9__angular_coverage=0.5, n9__tip_cross_correlation=-1.0,
             n9__extension_retraction_compensation=0.0, n9__synchrony_index=0.0, n9__soma_tip_coupling=0.0))
write('cell', G, [], expG, 'one unit with two tips')

# ============================== search, response, curves, field ==============================
# Parameters of the specification: grid cell 2 length units, lags up to 20, half-coverage fraction 0.5.
def EC(track, epoch, curve, lag, value):
    return [dict(track_id=track, epoch=epoch, curve=curve, lag=lag, value=value)]
def EF(subject, epoch, ref, **vals):
    return [dict(subject_id=subject, epoch=epoch, reference=ref, metric=k.replace('__', '.'), value=v) for k, v in vals.items()]
# A. x = 1..6 on a grid of 2: cells 0,1,1,2,2,3: four cells (area 16) over a path of 5; two of five steps end in a visited cell.
#    MSD(k) = k^2; every pair of steps has dot product 1.
expA += E('A_tip', 'all', '', n18__search_efficiency=3.2, n18__revisit_rate=0.4)
expA += EC('A_tip', 'all', 'n5.msd', 3, 9.0) + EC('A_tip', 'all', 'n5.velocity_autocorrelation', 2, 1.0) + EC('A_tip', 'all', 'n5.velocity_autocorrelation', 0, 1.0)
# B. Four cells (area 16) over a path of 8*sqrt(2); the last step returns to the first cell. MSD(2) = 16; steps two apart are opposite: -8.
expB += E('B_tip', 'all', '', n18__search_efficiency=s2, n18__revisit_rate=0.25)
expB += EC('B_tip', 'all', 'n5.msd', 2, 16.0) + EC('B_tip', 'all', 'n5.velocity_autocorrelation', 2, -8.0) + EC('B_tip', 'all', 'n5.velocity_autocorrelation', 0, 8.0)
# D. Speeds 1,1 before and 1,1 after the event: gain 0; no post-event speed leaves the baseline range, so no latency.
expD += E('D_tip', 'post', '', n12__response_gain=0.0, n12__response_latency=None)
# G. Unit U1: T1 visits cells 0,1,2,2,3 and T2 cells -4,-3,-2,-2,-1: eight cells; four are visited by the second frame,
#    one minute after the start. All positions are collinear: the territory has no area and coverage is not defined.
expG += EU('U1', 'all', '', n10__territory_coverage=None, n10__full_surveillance_time=1.0)
# H. A field of four tips, each in its own unit, converging on the origin along the axes at one length unit per frame:
#    (4,0),(3,0),(2,0); (-4,0),(-3,0),(-2,0); (0,4),(0,3),(0,2); (0,-4),(0,-3),(0,-2).
#    Regression of the step on position: slope of dx on x = -(4+3+4+3)/(16+9+16+9) = -0.28, the same for dy on y, no cross terms:
#    divergence -0.56 per frame. No two units share a grid cell: overlap 0. Each tip: two cells (area 8) over a path of 2; the second
#    step ends in the cell already visited. Each unit has visited half of its two cells at its first frame.
H = [dict(id='H_T%d' % (k + 1), role='tip', scope='track', unit='U%d' % (k + 1), pos={f: (ax * (5 - f), ay * (5 - f)) for f in (1, 2, 3)})
     for k, (ax, ay) in enumerate(((1.0, 0.0), (-1.0, 0.0), (0.0, 1.0), (0.0, -1.0)))]
expH = (EF('S1', 'all', '', n10__velocity_divergence=-0.56, n10__territory_overlap=0.0, n10__speed_spatial_autocorrelation=None)
        + E('H_T1', 'all', '', n18__search_efficiency=4.0, n18__revisit_rate=0.5) + EU('U1', 'all', '', n10__full_surveillance_time=0.0, n10__territory_coverage=None))
write('field', H, [], expH, 'four tips converging on the origin')

# ============================== distributions and tests with a p-value ==============================
# The two special functions are checked against values obtained without any of the three engines: the Student t tail by Simpson
# integration of its density (below), the normal tail by the complementary error function of the standard library. The exact
# sign-flip null is enumerated by brute force (below). The generator is checked against R's built-in L'Ecuyer-CMRG stream.
import math, itertools
from fractions import Fraction as Fr


def _t_two_sided(t, df, n=200000):
    c = math.exp(math.lgamma((df + 1) / 2) - math.lgamma(df / 2)) / math.sqrt(df * math.pi)
    f = lambda x: c * (1 + x * x / df) ** (-(df + 1) / 2)
    h = abs(t) / n
    return 1 - 2 * (f(0) + f(abs(t)) + sum((4 if i % 2 else 2) * f(i * h) for i in range(1, n))) * h / 3


def _flip_null(dd):
    inc = [b - a for a, b in zip(dd, dd[1:])]; out = []
    for sg in itertools.product((1, -1), repeat=len(inc)):
        y = [0.0]
        for s_, v in zip(sg, inc):
            y.append(y[-1] + s_ * v)
        rmax = 1 + sum(1 for i in range(1, len(y)) if y[i] > max(y[:i])); rmin = 1 + sum(1 for i in range(1, len(y)) if y[i] < min(y[:i]))
        out.append((rmax + rmin, rmin - rmax, max(y)))
    return out


def ED(subject, epoch, ref, dist, counts):
    return [dict(subject_id=subject, epoch=epoch, reference=ref, distribution=dist, bin=b, value=c) for b, c in counts.items()]


def ES(**vals):
    return [dict(selftest=k.replace('__', '.'), value=v) for k, v in vals.items()]


# I. Two tips on the +x axis, soma at the origin, eight frames.
#    T1 ranges 2,3,5,4,6,7,6,9: range rates +1,+2,-1,+2,+1,-1,+3 (mean 1, sum of squared deviations 14, lag-1 products -8).
#      r1 = -4/7, so n * (1 - r1) / (1 + r1) = 77/3 is above n and n_eff is limited to n = 7: t = 1 / sqrt((14/6)/7) = sqrt(3), 6 degrees of freedom.
#      Signs + + - + + - +: 5 positive, 2 negative, 5 runs; mean 27/7, variance 260/294: z = (8/7) / sqrt(260/294).
#      Records: maxima at 2,3,5,6,7,9 (6), minima at 2 (1): count 7, asymmetry -5, maximum excursion 7. Seven increments: the null is exact, 128 patterns.
#      The range never falls below its start: 7 steps without return, null probability 2 * C(14,7) / 4^7.
#      Bearing to the soma: pi on the 5 outward steps, 0 on the 2 inward steps: mean cosine -3/7, resultant length 3/7 (below 0.53).
#    T2 ranges 1,2,3,4,3,2,1,2: rates +1,+1,+1,-1,-1,-1,+1 (mean 1/7). Deviations 6/7 (four) and -8/7 (three): sum of squares 48/7,
#      lag-1 products 104/49: r1 = 13/42, n_eff = 7 * (29/42) / (55/42) = 203/55; SD^2 = 8/7; t = (1/7) / sqrt((8/7) / (203/55)).
I = [dict(id='I_soma', role='reference:soma', scope='unit', unit='U1', pos={f: (0.0, 0.0) for f in range(1, 9)}),
     dict(id='I_T1', role='tip', scope='track', unit='U1', pos={f + 1: (float(v), 0.0) for f, v in enumerate((2, 3, 5, 4, 6, 7, 6, 9))}),
     dict(id='I_T2', role='tip', scope='track', unit='U1', pos={f + 1: (float(v), 0.0) for f, v in enumerate((1, 2, 3, 4, 3, 2, 1, 2))})]
_nl = _flip_null([2, 3, 5, 4, 6, 7, 6, 9]); _B = len(_nl)
_Rl = 3 / 7
_t2 = (1 / 7) / math.sqrt((8 / 7) / (203 / 55))
expI = (E('I_T1', 'all', 'soma', n15__adjusted_drift_test__t=3 ** 0.5, n15__adjusted_drift_test__n_eff=7.0, n15__adjusted_drift_test__p=_t_two_sided(3 ** 0.5, 6),
          n15__sign_runs_test__p=math.erfc(((8 / 7) / math.sqrt(260 / 294)) / math.sqrt(2)),
          n15__record_count__p_signflip=sum(1 for r in _nl if r[0] >= 7) / _B, n15__record_asymmetry__p_signflip=sum(1 for r in _nl if abs(r[1]) >= 5) / _B,
          n15__maximum_excursion__p_signflip=min(1.0, 2 * min(sum(1 for r in _nl if r[2] >= 7) / _B, sum(1 for r in _nl if r[2] <= 7) / _B)),
          n15__record_count__p_floor=1 / 128, n15__survival_no_return__steps=7.0, n15__survival_no_return=2 * math.comb(14, 7) / 4 ** 7,
          n6__angular_concentration=2 * _Rl + _Rl ** 3 + 5 * _Rl ** 5 / 6, n6__angular_concentration__resultant_length=_Rl,
          n6__angular_concentration__v_test_p=0.5 * math.erfc(-(3 / 7) * math.sqrt(7)))
        + E('I_T2', 'all', 'soma', n15__adjusted_drift_test__n_eff=203 / 55, n15__adjusted_drift_test__t=_t2, n15__adjusted_drift_test__p=_t_two_sided(_t2, 203 / 55 - 1),
            n15__survival_no_return__steps=7.0)
        # Subject S1, both tips. Displacements at lag 1: T1 1,2,1,2,1,1,3 and T2 seven of 1; bins of 0.5: 1 is bin 2, 2 is bin 4, 3 is bin 6.
        + ED('S1', 'all', '', 'n5.displacement_distribution.lag1', {2: 11, 4: 2, 6: 1})
        # Lag 5: T1 |7-2|, |6-3|, |9-5| = 5, 3, 4 (bins 10, 6, 8); T2 1, 1, 1 (bin 2).
        + ED('S1', 'all', '', 'n5.displacement_distribution.lag5', {10: 1, 6: 1, 8: 1, 2: 3})
        # Range increments: +1 six times (bin 2), +2 twice (bin 4), -1 five times (bin -2), +3 once (bin 6).
        + ED('S1', 'all', 'soma', 'n1.range_rate', {2: 6, 4: 2, -2: 5, 6: 1})
        # Turning angles: T1 0,pi,pi,0,pi,pi and T2 0,0,pi,0,0,pi; bins of pi/12 from -pi: 0 is bin 12, pi is the last bin, 23.
        + ED('S1', 'all', '', 'n5.turning_angle_distribution', {12: 6, 23: 6})
        # Bearings: pi on 5 + 4 outward steps, 0 on 2 + 3 inward steps.
        + ED('S1', 'all', 'soma', 'n1.bearing_to_reference', {23: 9, 12: 5})
        # Generator: the first three draws of MRG32k3a from the seed (12345 six times), as R's built-in L'Ecuyer-CMRG returns them.
        # Student t, two-sided, t = 2 with 2 degrees of freedom: 1 - t / sqrt(2 + t^2) = 1 - 2 / sqrt(6). Normal, two-sided, z = 1: erfc(1 / sqrt(2)).
        + ES(mrg32k3a__draw1=0.12701112204657714, mrg32k3a__draw2=0.3185275653967945, mrg32k3a__draw3=0.30918601558327008,
             student_t__two_sided__t2_df2=1 - 2 / 6 ** 0.5, normal__two_sided__z1=math.erfc(1 / 2 ** 0.5)))
write('tests', I, [], expI, 'two tips for the tests with a p-value and the distributions')
# C. One missing frame (frame 4): one gap of length 1.
expC += ED('S1', 'all', '', 'n0.gap_length_spectrum', {1: 1})

# ============================== summaries and contrasts between groups ==============================
# J. Six subjects, one tip each, walking straight along +x for four frames at a constant speed: 1, 2, 3 in group G1 and 2, 4, 6 in group G2.
#    Mean speed per track is the speed. G1: mean 2, SD 1, median 2. G2: mean 4, SD 2, median 4.
#    G2 minus G1: difference 2; pooled SD sqrt((2*1 + 2*4)/4) = sqrt(2.5); small-sample factor 1 - 3/(4*4 - 1) = 0.8: g = 1.6 / sqrt(2.5).
#    Difference of medians 2. Wasserstein-1 with equal sizes: mean |a(i) - b(i)| over the ordered values = (1 + 2 + 3)/3 = 2.
#    Permutation: C(6,3) = 20 relabellings, all enumerated below; with equal sizes each split has a mirror, so the smallest attainable p is 2/20 = 0.1.
def ECN(contrast, epoch, ref, metric, **vals):
    return [dict(contrast=contrast, epoch=epoch, reference=ref, metric=metric, column=k, value=v) for k, v in vals.items()]
def ESM(group, epoch, ref, metric, **vals):
    return [dict(group=group, epoch=epoch, reference=ref, metric=metric, column=k, value=v) for k, v in vals.items()]
_sp = {'S1': 1.0, 'S2': 2.0, 'S3': 3.0, 'S4': 2.0, 'S5': 4.0, 'S6': 6.0}
J = [dict(id='J_' + k, role='tip', scope='track', unit='U_' + k, subject=k, pos={f: (v * f, 0.0) for f in range(1, 5)}) for k, v in _sp.items()]
_pool = [1.0, 2.0, 3.0, 2.0, 4.0, 6.0]
_cnt = sum(1 for c in itertools.combinations(range(6), 3) if abs((18 - sum(_pool[i] for i in c)) / 3 - sum(_pool[i] for i in c) / 3) >= 2 - 1e-12)
expJ = (ECN('G2 minus G1', 'all', '', 'n3.mean_speed', difference=2.0, hedges_g=1.6 / 2.5 ** 0.5, median_difference=2.0, wasserstein_1=2.0,
            permutation_p=_cnt / 20, p_floor=0.1, n_first=3, n_second=3, relabellings=20)
        + ESM('G1', 'all', '', 'n3.mean_speed', mean=2.0, sd=1.0, median=2.0, n_tracks=3) + ESM('G2', 'all', '', 'n3.mean_speed', mean=4.0, sd=2.0, median=4.0, q25=3.0, q75=5.0))
#   equivalence: a difference of 2 lies inside a margin of 100, and its interval beyond none of the two sides of it.
_eq = lambda c, v: [dict(landscape='equivalence', column=c, value=v, key=dict(contrast='G2 minus G1', epoch='all', reference='', metric='n3.mean_speed', unit_of_inference='track', scale='difference'))]
write('groups', J, [], expJ + _eq('inside', 1) + _eq('beyond', 0) + _eq('estimate', 2.0), 'two groups of three subjects', groups={'S1': 'G1', 'S2': 'G1', 'S3': 'G1', 'S4': 'G2', 'S5': 'G2', 'S6': 'G2'},
      declared=dict(equivalence_margin={'n3.mean_speed': 100}, equivalence_reason='fixture'))

# K. Back and forth between x = 0 and x = 1, five frames: four steps of length 1, every turn a reversal (mean cosine -1, no spread):
#    the sinuosity formula has a zero denominator and is not defined; the mean speed is 1; the walk ends where it began, straightness 0.
K = [dict(id='K_tip', role='tip', scope='track', unit='U1', pos={f: (float((f - 1) % 2), 0.0) for f in range(1, 6)})]
expK = E('K_tip', 'all', '', n2__sinuosity=None, n3__mean_speed=1.0, n2__straightness=0.0)
write('reversal', K, [], expK, 'back and forth')

# ============================== the landscape (level N7), with the response radius ==============================
# L. One soma at the origin. Tips T1, T2, T3 alternate between 10.2 and 11.2 length units from it for 21 frames (20 steps each, on
#    the +x, +y and -x axes): 60 steps in the band [10, 12) of width 2. Increments +1, -1, ...: drift 0 in every resample of tracks
#    (each track sums to zero), interval [0, 0], diffusion mean(1) / 2 = 0.5. Potential: 30 steps start in [10, 11) and 30 in [11, 12)
#    (bands of width 1), U = 0 for both. Tether of T1: pairs alternate, r1 = -1, corrected -1.1, not in (0, 1): missing.
#    T4 on the -y axis at ranges 25, 26, 28, 27, 29, 28, 30, 29, 31, 30, 32: ten steps, too few for any band; its tether is computed
#    below from the pairs (d[i], d[i+1]) with the corrected lag-1 autocorrelation r1 + (1 + 3 r1) / n.
def EL(table, column, value, **key):
    return [dict(landscape=table, key=key, column=column, value=value)]
_alt = {f: 10.2 if f % 2 == 1 else 11.2 for f in range(1, 22)}
_t4 = [25, 26, 28, 27, 29, 28, 30, 29, 31, 30, 32]
Lt = [dict(id='L_soma', role='reference:soma', scope='unit', unit='U1', pos={f: (0.0, 0.0) for f in range(1, 22)}),
      dict(id='L_T1', role='tip', scope='track', unit='U1', pos={f: (v, 0.0) for f, v in _alt.items()}),
      dict(id='L_T2', role='tip', scope='track', unit='U1', pos={f: (0.0, v) for f, v in _alt.items()}),
      dict(id='L_T3', role='tip', scope='track', unit='U1', pos={f: (-v, 0.0) for f, v in _alt.items()}),
      dict(id='L_T4', role='tip', scope='track', unit='U1', pos={f + 1: (0.0, -float(v)) for f, v in enumerate(_t4)})]
_d0, _d1 = _t4[:-1], _t4[1:]; _n = len(_d0); _m0 = sum(_d0) / _n; _m1 = sum(_d1) / _n
_r1 = sum((a_ - _m0) * (b_ - _m1) for a_, b_ in zip(_d0, _d1)) / math.sqrt(sum((a_ - _m0) ** 2 for a_ in _d0) * sum((b_ - _m1) ** 2 for b_ in _d1))
_rc = _r1 + (1 + 3 * _r1) / _n; _k4 = -math.log(_rc)
expL = (EL('landscape_fields', 'drift', 0.0, group='G', epoch='all', reference='soma', bin=5) + EL('landscape_fields', 'drift_ci90_low', 0.0, group='G', epoch='all', reference='soma', bin=5)
        + EL('landscape_fields', 'drift_ci90_high', 0.0, group='G', epoch='all', reference='soma', bin=5) + EL('landscape_fields', 'diffusion', 0.5, group='G', epoch='all', reference='soma', bin=5)
        + EL('landscape_fields', 'n_steps', 60, group='G', epoch='all', reference='soma', bin=5) + EL('landscape_fields', 'n_tracks', 3, group='G', epoch='all', reference='soma', bin=5)
        + EL('landscape_potential', 'potential', 0.0, group='G', epoch='all', bin=10) + EL('landscape_potential', 'potential', 0.0, group='G', epoch='all', bin=11)
        + EL('landscape_tracks', 'value', None, track_id='L_T1', epoch='all', metric='n7.tether_stiffness')
        + EL('landscape_tracks', 'value', _k4, track_id='L_T4', epoch='all', metric='n7.tether_stiffness')
        + EL('landscape_tracks', 'value', 1 / _k4, track_id='L_T4', epoch='all', metric='n7.tether_relaxation_time'))
assert 0 < _rc < 1, _rc
write('landscape', Lt, [], expL, 'alternating ranges and one irregular series')

# ---- cards of speed and range. All tips move along x with the soma at the origin, starting at x = 100 (circle and straight carry the shapes).
#  M_states: radial states outward, outward, inward repeated 8 times (24 steps). Speeds: 1 for 12 steps, then 3 for 12.
#    23 step pairs: 8 out->out, 8 out->in, 7 in->out; P(out->out) = P(out->in) = 1/2, P(in->out) = 1, so the stationary distribution is
#    outward 2/3, inward 1/3. Past the first dwell (its start is not seen) an outward dwell is never left after one step and always after
#    two: memory 1 (inward dwells last one step and carry no comparison).
#    One-step information: past (16 out, 7 in), next (15 out, 8 in), joint (8, 8, 7): the Miller-Madow terms cancel (1 + 1 - 2 = 0).
#    Bearing: 0 on 8 steps, pi on 16: resultant 1/3 < 0.53, kappa = 2 R + R^3 + 5 R^5 / 6; Fisher information kappa I1(kappa) / I0(kappa).
#    Change point: D1 = (4 / 23) / 2, D2 = (8 / 22) / 2, r held at 0.5: penalty 3 log(24) * 6 * 2 / 23 = 4.97, gain 24: one, at step 13 (12 min).
#  M_impulse: outward, speed 1 except the fifth of 16 steps, 2. The deviation from the mean is an impulse: flat power, slope 0.
#  M_trend: outward, speed t for t = 1..24. The profile is a parabola with leading coefficient 1/2; the residual of a parabola a t^2 about
#    its line over w points has mean square a^2 (w^2 - 1)(w^2 - 4) / 180, in every window; w = 4, 5, 6.
#  M_ballistic: outward, 6 steps of 2: <r^q> = (2 k)^q, so zeta(q) = q, alpha = 2 and K = 4 / 4 = 1; positions on a line: anisotropy 1.
def _walk(steps, x0=100.0):
    x = [x0]
    for d in steps:
        x.append(x[-1] + d)
    return {f + 1: (v, 0.0) for f, v in enumerate(x)}
_H = lambda *c: -sum(v / sum(c) * math.log2(v / sum(c)) for v in c)
_R = 1 / 3; _kap = 2 * _R + _R ** 3 + 5 * _R ** 5 / 6
_I = lambda nu, z: sum((z / 2) ** (2 * j + nu) / (math.factorial(j) * math.factorial(j + nu)) for j in range(30))
_lw = [math.log(w) for w in (4, 5, 6)]; _lf = [0.5 * math.log((w * w - 1) * (w * w - 4) / 720) for w in (4, 5, 6)]
_mw, _mf = sum(_lw) / 3, sum(_lf) / 3; _dfa = sum((a_ - _mw) * (b_ - _mf) for a_, b_ in zip(_lw, _lf)) / sum((a_ - _mw) ** 2 for a_ in _lw)
Mt = [dict(id='M_soma', role='reference:soma', scope='unit', unit='U1', pos={f: (0.0, 0.0) for f in range(1, 27)}),
      dict(id='M_states', role='tip', scope='track', unit='U1', pos=_walk([(1 if j < 12 else 3) * (-1 if j % 3 == 2 else 1) for j in range(24)])),
      dict(id='M_impulse', role='tip', scope='track', unit='U1', pos=_walk([2 if j == 4 else 1 for j in range(16)])),
      dict(id='M_trend', role='tip', scope='track', unit='U1', pos=_walk(range(1, 25))),
      dict(id='M_ballistic', role='tip', scope='track', unit='U1', pos=_walk([2] * 6))]
expM = (E('M_states', 'all', '', n3__change_points__count=1, n3__change_points__first_time=12.0, n2__gyration_anisotropy=1.0)
        + E('M_states', 'all', 'soma', n4__stationary_distribution__outward=2 / 3, n4__stationary_distribution__zero=0.0, n4__stationary_distribution__inward=1 / 3,
            n4__semi_markov_memory=1.0, n11__predictive_information=_H(16, 7) + _H(15, 8) - _H(8, 8, 7), n11__direction_fisher_information=_kap * _I(1, _kap) / _I(0, _kap))
        + E('M_impulse', 'all', '', n3__spectral_slope=0.0, n3__hurst_exponent=None) + E('M_trend', 'all', '', n3__hurst_exponent=_dfa)
        + E('M_ballistic', 'all', '', n5__generalized_diffusion_coefficient=1.0, n5__moment_scaling_spectrum__q1=1.0, n5__moment_scaling_spectrum__q2=2.0,
            n5__moment_scaling_spectrum__q4=4.0, n3__change_points__count=None, n3__spectral_slope=None)
        + E('M_ballistic', 'all', 'soma', n11__predictive_information=None, n11__direction_fisher_information=None, n4__stationary_distribution__outward=1.0))
#  M_turn: four steps along x, four along y, all of length 1. Mean squared displacements: 1; (6 * 4 + 2) / 7 = 26/7; (4 * 9 + 2 * 5) / 6 = 23/3.
#    The ratio of the increments, (23/3 - 26/7) / (26/7 - 1) = 83/57, is that of a persistent walk with x = dt / P, found here by bisection.
#    One quarter turn in seven: <cos> = 6/7, stiffness 1 / (2 ln(7/6)); both straight parts are directed runs: activity 1.
#  M_states: outward pairs keep the direction, the inward step between them does not: 16 of 24 steps in directed runs.
#  M_ballistic: divider dimension 1; no persistence time (straight). Its explored area counts the lattice centres within 2 of a mark, here
#    over the whole box.
_f = lambda x: (x - math.exp(-2 * x) * (1 - math.exp(-x))) / (x - math.exp(-x) * (1 - math.exp(-x)))
_lo, _hi = 0.01, 10.0
for _ in range(200):
    _x = (_lo + _hi) / 2; _lo, _hi = (_x, _hi) if _f(_x) > 83 / 57 else (_lo, _x)
_SP = math.sqrt((26 / 7 - 1) / (2 * (_x - math.exp(-_x) * (1 - math.exp(-_x)))))
_bx = [100 + 2 * k for k in range(7)]
_area = 0.04 * sum(any(((i + 0.5) * 0.2 - b_) ** 2 + ((j + 0.5) * 0.2) ** 2 <= 4 for b_ in _bx) for i in range(480, 580) for j in range(-15, 15))
Mt.append(dict(id='M_turn', role='tip', scope='track', unit='U1', pos={f + 1: (100.0 + min(f, 4), float(max(f - 4, 0))) for f in range(9)}))
_mx = [min(f, 4) for f in range(9)]; _my = [max(f - 4, 0) for f in range(9)]
_rg = math.sqrt(sum((v - sum(_mx) / 9) ** 2 for v in _mx) / 9 + sum((v - sum(_my) / 9) ** 2 for v in _my) / 9)
expM += (E('M_turn', 'all', '', n5__persistence_time=1 / _x, n5__persistence_length=_SP, n20__persistence_number=_SP / _rg, n20__observation_deborah_number=1 / _x / 8,
           n20__activity_ratio=1.0, n17__bundle_persistence_length=1 / (2 * math.log(7 / 6)))
         + E('M_states', 'all', '', n20__activity_ratio=2 / 3)
         + E('M_ballistic', 'all', '', n2__path_fractal_dimension=1.0, n5__persistence_time=None, n2__explored_area_rate=_area / 6, n17__bundle_persistence_length=None))
write('memory', Mt, [], expM, 'state memory, one change of speed, an impulse, a trend and a ballistic walk')
#   circle: x = 2, 0, -2, 0, 2 and y = 0, 2, 0, -2, 0: variances 2.24 and 1.6, covariance 0: anisotropy (0.64 / 3.84)^2 = 1 / 36.
#   mean squared displacements 8, 16, 8 at lags 1 to 3: the second increment is negative, no persistence; quarter turns only: no directed run.
expB += E('B_tip', 'all', '', n2__gyration_anisotropy=1 / 36, n5__persistence_time=0.0, n5__persistence_length=0.0, n20__activity_ratio=0.0, n17__bundle_persistence_length=0.0)
# ---- geometry of a square. Tip at (0,0), (1,0), (1,1), (0,1); soma at (-2,0), (-2,0), (-3,0), (-3,0); lesion at (0,-5) throughout.
#   steps (1,0), (0,1), (-1,0): accelerations (-1,1), (-1,-1), jerk (0,-2), quarter turns over unit steps: curvature pi/2.
#   second step relative to the soma, which moves by (-1,0): (1,1). Ranges to the lesion 5, sqrt 26, sqrt 37, 6. Its bearing seen from the
#   lesion goes from (0,5) to (1,5): -atan(1/5). First mark against the axis lesion to soma, (-2,5) x (0,5) = -10: side -1.
#   ranges to the soma 2, 3, sqrt 17, sqrt 10; with the soma held at step 2 the range would end at sqrt 10: its part is sqrt 17 - sqrt 10.
#   mean steps of the three marks (1,0)/3, (-1,1)/3, (-1,0)/3: rms speed sqrt((1 + 2 + 1) / 27), net drift |(-1,1)| / 9. No gaps: 2 frames.
Q_ = [dict(id='Q_les', role='reference:lesion', scope='unit', unit='U1', pos={f: (0.0, -5.0) for f in range(1, 5)}),
      dict(id='Q_soma', role='reference:soma', scope='unit', unit='U1', pos={1: (-2.0, 0.0), 2: (-2.0, 0.0), 3: (-3.0, 0.0), 4: (-3.0, 0.0)}),
      dict(id='Q_tip', role='tip', scope='track', unit='U1', pos={1: (0.0, 0.0), 2: (1.0, 0.0), 3: (1.0, 1.0), 4: (0.0, 1.0)})]
_S = lambda col, val, f, ref=None: EL('steps_reference' if ref else 'steps', col, val, track_id='Q_tip', epoch='all', frame0=f, **(dict(reference=ref) if ref else {}))
_var = lambda v: sum((a_ - sum(v) / len(v)) ** 2 for a_ in v) / len(v)
_r17, _r10 = 17 ** 0.5, 10 ** 0.5
expQ = (_S('acceleration_x', -1.0, 1) + _S('acceleration_y', 1.0, 1) + _S('acceleration_x', -1.0, 2) + _S('acceleration_y', -1.0, 2) + _S('jerk_x', 0.0, 1) + _S('jerk_y', -2.0, 1)
        + _S('path_curvature', math.pi / 2, 1) + _S('relative_dx', 1.0, 2, 'soma') + _S('relative_dy', 1.0, 2, 'soma') + _S('radial_acceleration', 37 ** 0.5 - 2 * 26 ** 0.5 + 5, 1, 'lesion')
        + _S('angular_velocity', -math.atan(0.2), 1, 'lesion') + _S('axis_side', -1.0, 1, 'soma') + _S('axis_side', -1.0, 1, 'lesion')
        + EL('metrology', 'value', _var([0, _r17 - _r10, 0]) / _var([1, _r17 - 3, _r10 - _r17]), quantity='n0.reference_noise_share.range_rate', reference='soma')
        + EL('metrology', 'value', 0.0, quantity='n0.reference_noise_share.range_rate', reference='lesion')
        + EL('metrology', 'value', (4 / 27) ** 0.5, quantity='n0.field_drift.rms_speed', reference='') + EL('metrology', 'value', 2 ** 0.5 / 9, quantity='n0.field_drift.net_speed', reference='')
        + EL('metrology', 'value', 2.0, quantity='n0.effective_temporal_resolution', reference=''))
write('primitives', Q_, [], expQ, 'derived step columns and metrology')
# ---- response to an event at frame 3: the lesion at the origin, the tip from x = 20 to 10 in ten steps of 1: the approach is 0, 1, ..., 10,
#   half of the largest after 5 steps, 10% after 1 and 90% after 9: rise time 8.
V_ = [dict(id='V_les', role='reference:lesion', scope='subject', pos={f: (0.0, 0.0) for f in range(3, 14)}),
      dict(id='V_tip', role='tip', scope='track', unit='U1', pos={**{1: (20.0, 1.0), 2: (20.0, 0.5)}, **{3 + k: (20.0 - k, 0.0) for k in range(11)}})]
evV = [dict(dataset_id='response', event_id='E1', name='lesion', scope='subject', scope_id='S1', frame=3, reference_track_id='V_les', boundary_policy='exclude_crossing_step')]
#   every step approaches by 1 per frame: the response surface is 1 in both cells it visits (ranges 20 to 30: one step; 10 to 20: nine).
_srf = lambda b, n: EL('ensemble_maps', 'value', 1.0, metric='n10.response_surface', group='G', epoch='post', reference='lesion', bin1=b, bin2=0) + EL('ensemble_maps', 'n', n, metric='n10.response_surface', group='G', epoch='post', reference='lesion', bin1=b, bin2=0)
#   a second tip zigzags toward the lesion from x = 60 (y = 0, 5, 0, ...). Sensing: the cue is declared; the observed <cos> pools the ten steps of
#   each tip (the first tip always heads straight: cos = 1), the best <cos> is sqrt(pi y / 2) e^-y (I0(y) + I1(y)).
V_.append(dict(id='V_zig', role='tip', scope='track', unit='U1', pos={**{1: (60.0, 1.0), 2: (60.0, 0.5)}, **{3 + k: (60.0 - k, 5.0 * (k % 2)) for k in range(11)}}))
_cs = []
for _k in range(10):
    _p, _q = (60 - _k, 5 * (_k % 2)), (59 - _k, 5 * ((_k + 1) % 2)); _u = (_q[0] - _p[0], _q[1] - _p[1]); _cs.append(-(_u[0] * _p[0] + _u[1] * _p[1]) / (math.hypot(*_u) * math.hypot(*_p)))
_phys = dict(cue_uM=0.01, cue_diffusion_um2_min=6000.0, cue_gradient_per_um=0.02, sensing_time_min=0.1)
_y = 3 * math.pi * 6000 * 0.36 ** 3 * 0.1 * 0.01 * 602.214 * 0.02 ** 2; _best = math.sqrt(math.pi * _y / 2) * math.exp(-_y) * (_I(0, _y) + _I(1, _y))
_sens = EL('physical_groups', 'value', math.sqrt(math.log((10 + sum(_cs)) / 20) / math.log(_best)), group='G', epoch='post', reference='lesion', metric='n11.sensing_limit_ratio')
#   declared target: the lesion within 15. The first tip gets there after five steps, the second stays beyond 50: half captured; after the event at
#   5 the survival curve is 1/2: median 5.
_dg = lambda m, v, ref='lesion', ep='post': EL('declared_groups', 'value', v, group='G', epoch=ep, reference=ref, metric=m)
write('response', V_, evV, _dg('n6.capture_probability', 0.5) + _dg('n6.first_passage_time.median', 5.0) + EL('declared_tracks', 'first_passage_time', 5.0, track_id='V_tip', epoch='post', reference='lesion')
      + EL('declared_tracks', 'first_passage_time', None, track_id='V_zig', epoch='post', reference='lesion') + _sens + EL('signalling_tracks', 'rise_time', 8.0, track_id='V_tip') + EL('signalling_tracks', 'onset', 5.0, track_id='V_tip') + _srf(2, 1) + _srf(1, 9), 'a steady approach after an event', physics=_phys, declared=dict(target_radius=dict(lesion=15)))
# ---- a crowd: five cells with one tip each, moving outward at a constant speed v = 3, ..., 7 for five steps from a range of v^2 - 2 v, so that the
#   mean range at the start of the steps is v^2: speed grows as range^(1/2). The somas are marked in frames 1 to 8, the tips in 2 to 7: all seen
#   whole, lifetime 6. Mean squared displacements v^2 = 9, 16, 25, 36, 49: mean 27, variance 202.8. No spread about the drift: length 0.
W_ = []
for _v in range(3, 8):
    W_ += [dict(id='W_soma%d' % _v, role='reference:soma', scope='unit', unit='U%d' % _v, pos={f: (0.0, 200.0 * _v) for f in range(1, 9)}),
           dict(id='W_tip%d' % _v, role='tip', scope='track', unit='U%d' % _v, pos={2 + k: (float(_v * _v - 2 * _v + k * _v), 200.0 * _v) for k in range(6)})]
_en = lambda m, v, ref='', ep='all': EL('ensemble_metrics', 'value', v, group='G', epoch=ep, reference=ref, metric=m)
expW = (_en('n20.speed_length_allometry', 0.5, 'soma') + _en('n5.ergodicity_breaking', 202.8 / 27 ** 2) + _en('n20.drift_diffusion_length', 0.0, 'soma')
        + _en('n9.protrusion_lifetime.median', 6.0) + _en('n9.protrusion_lifetime.share_seen_whole', 1.0) + _en('n13.variance_partition.track', None) + _en('n5.step_tail_exponent.mu', None))
#   bridge cards of the tip at v = 3 um/min, constants of spec/physics.yaml written out: 3 / 0.0027 subunits a minute; free elongation
#   v0 = 0.0027 (696 * 10 - 84); load (4.1 / 2.7) ln(v0 / 3); friction 6 pi eta a = 6 pi * 0.85e-3 * 0.36 / 60 pN min/um; five steps of 3 um: work
#   friction * 9 * 5 / 0.0041 k_B T; one ATP per 2.7 nm; one filament on a process 9 um long: k_on * 9 / (602.214 pi a^2 * 120).
_pt = lambda m, v, ref='', t='W_tip3': EL('physical_tracks', 'value', v, track_id=t, epoch='all', reference=ref, metric=m)
_pg = lambda m, v, g='constants', ep='all', ref='': EL('physical_groups', 'value', v, group=g, epoch=ep, reference=ref, metric=m)
_v0 = 0.0027 * (696 * 10 - 84); _fr = 6 * math.pi * 0.85e-3 * 0.36 / 60
expW += (_pt('n8.subunit_addition_rate', 3 / 0.0027, 'soma') + _pt('n8.implied_monomer_concentration', (3 / 0.0027 + 84) / 696, 'soma') + _pt('n8.ratchet_load', 4.1 / 2.7 * math.log(_v0 / 3), 'soma')
         + _pt('n8.rate_limiting_polymer.actin', 3 / _v0, 'soma') + _pt('n8.rate_limiting_polymer.microtubule', 3 / 16, 'soma') + _pt('n8.catastrophe_capping_ratio', 0.0, 'soma') + _pt('n8.depolymerization_rate', None, 'soma')
         + _pt('n17.drag_force', 3 * _fr) + _pt('n17.reynolds_number', 1000 * 3e-6 / 60 * 0.36e-6 / 0.85e-3) + _pt('n7.work_toward_target', _fr * 45 / 0.0041, 'soma') + _pt('n7.power_toward_target', _fr * 9 / 0.0041, 'soma')
         + _pt('n8.surveillance_energy_cost', 3 / 0.0027) + _pt('n20.damkohler_number', 696 * 9 / (602.214 * math.pi * 0.36 ** 2 * 120), 'soma') + _pt('n8.advance_quantum', None, 'soma')
         + _pg('n8.subunit_addition_rate', 5 / 0.0027, 'G', 'all', 'soma') + _pg('n8.atp_per_length', 1 / 0.0027) + _pg('n17.membrane_tension_load', 2 * math.pi * math.sqrt(2 * 0.27 * 3))
         + _pg('n8.min_filament_number', 63 / (4.1 / 2.7 * math.log(10 / 0.12))))
# ---- fits: five groups of one cell, each with five identical tips on the x axis (the event group has one tip).
#   decay: ranges 10, 9 and then d(i+1) = d(i) - 0.1 d(i-1), 22 frames, so the rate of a step is exactly -0.1 times the range one step earlier: the
#     sets that contain the linear term fit exactly (residual at the floor, equal), one with one term and four with two terms, n = 5 * 20 = 100 steps;
#     each extra term costs log(100), a weight of 1/sqrt(100): weight of the linear term alone = 1 / (1 + 4 / 10); its coefficient is -0.1.
#   back: ranges 2, 3, 2, 3, ...: velocity autocorrelation (-1)^k, so the first response is -1 and the later ones 0: kernel 2 at lag 0, 0 beyond.
#   ahead: x = 1, 2, 3, ...: velocity autocorrelation 1 at every lag: kernel 0 at every lag; the walk is directed (exact fit): weight 1.
#   blocks: steps of 1 (four) and 4 (four) in turn, 41 steps: slow 21 of 41 steps; from each state 15 of 20 transitions stay: dwell 1 / (1 - 0.75) = 4.
#   event: 20 frames alternating between 9 and 11 (mean 10, no positive memory: the forecast is the mean), then 10 frames at 5 with a lesion at 0:
#     approach 5; the pre-event variance per axis is 1/2 (x has 1, y has 0): 5 / sqrt(1/2). A tip that stays put is smoothed to its own place with velocity 0.
def _path(first, steps):
    p = [first]
    for u in steps:
        p.append(p[-1] + u)
    return p


_dec = [10.0, 9.0]
while len(_dec) < 22:
    _dec.append(_dec[-1] - 0.1 * _dec[-2])
Fx, expF_ = [], []
for g_, xs_ in (('decay', _dec), ('back', [2.0, 3.0] * 11), ('ahead', [float(i) for i in range(1, 23)]), ('blocks', _path(1.0, ([1.0] * 4 + [4.0] * 4) * 5 + [1.0])), ('event', [9.0, 11.0] * 10 + [5.0] * 10)):
    Fx.append(dict(id=g_ + '_soma', role='reference:soma', scope='unit', unit='U_' + g_, subject='S_' + g_, pos={f: (0.0, 0.0) for f in range(1, len(xs_) + 1)}))
    Fx += [dict(id='%s_%d' % (g_, k), role='tip', scope='track', unit='U_' + g_, subject='S_' + g_, pos={f + 1: (x, 0.0) for f, x in enumerate(xs_)}) for k in range(1, 2 if g_ == 'event' else 6)]
Fx.append(dict(id='event_lesion', role='reference:lesion', scope='subject', unit='', subject='S_event', pos={f: (0.0, 0.0) for f in range(21, 31)}))


def _f(table, metric, value, **key):
    return dict(landscape=table, column='value', value=value, key=dict(dict(epoch='all', reference='') if table != 'fit_curves' else dict(epoch='all', coordinate=''), metric=metric, **key))


expF_ += [_f('fit_groups', 'n7.force_law.weight: linear', 1 / 1.4, group='decay', reference='soma'), _f('fit_groups', 'n7.force_law.coefficient: linear in linear', -0.1, group='decay', reference='soma')]
expF_ += [_f('fit_curves', 'n7.memory_kernel', 2.0 if k == 0 else 0.0, group='back', lag=k) for k in range(11)] + [_f('fit_curves', 'n7.memory_kernel', 0.0, group='ahead', lag=k) for k in range(11)]
expF_ += [_f('fit_groups', 'n5.motion_model_class.share_directed', 1.0, group='ahead'), _f('fit_tracks', 'n5.motion_model_class.weight_directed', 1.0, track_id='ahead_1')]
expF_ += [_f('fit_groups', 'n4.speed_state_hmm.' + m, v, group='blocks') for m, v in (('mean_speed_slow', 1.0), ('mean_speed_fast', 4.0), ('occupancy_slow', 21 / 41), ('occupancy_fast', 20 / 41), ('dwell_slow', 4.0), ('dwell_fast', 4.0))]
expF_ += [_f('fit_tracks', 'n12.counterfactual_effect.' + m, v, track_id='event_1', epoch='post', reference='lesion') for m, v in (('approach', 5.0), ('final_approach', 5.0), ('final_in_sd', 5 * 2 ** 0.5))]
expF_ += [dict(landscape='fit_steps', column=c, value=v, key=dict(track_id='event_1', epoch='post', frame=25, quantity='smoothed_state')) for c, v in (('x', 5.0), ('y', 0.0), ('vx', 0.0), ('vy', 0.0))]
write('fits', Fx, [dict(dataset_id='fits', event_id='E1', name='lesion', scope='subject', scope_id='S_event', frame=21, reference_track_id='event_lesion', boundary_policy='exclude_crossing_step')], expF_, 'five groups for the fitted models', groups={'S_' + g: g for g in ('decay', 'back', 'ahead', 'blocks', 'event')})
# ---- systems: three groups.
#   search: five tips that take four steps of 1 and then stay for one step, five times: 20 of 25 steps move, 5 moves end in a pause: mean run 4, share
#     paused 1/5; at a detection rate of 1 the best share is 1 / (1 + sqrt(4)) = 1/3; the rate for which 1/5 is best is (4)^2 / 4 = 4.
#   answer: five tips at 100 for 20 frames, then a lesion at 0 and an approach speed 1 - exp(-(t - 3) / 4) at the middle of each step, t > 3: gain 1,
#     delay 3, no adaptation: the steady share is 1 over the speed of the last step. The tip of the first subject of this group also closes on the lesion.
#   loop: five tips at 10 for 20 frames; from the event the range falls by a tenth of the range one step earlier: rate 0.1, delay 1.5 steps, phase
#     margin pi/2 - 0.15, gain margin pi / 0.3.
#   square: one tip that visits the corners of a square of side 10: discs of radius 5 join, a hole appears at 5 and is filled at 5 sqrt(2).
import math as _m
_ap = [1 - _m.exp(-max(i + 0.5 - 3, 0) / 4) for i in range(25)]
_lp = [10.0, 10.0]
while len(_lp) < 28:
    _lp.append(_lp[-1] - 0.1 * _lp[-2])
Y_, expY = [], []
for g_, xs_ in (('search', _path(0.0, [1.0, 1.0, 1.0, 1.0, 0.0] * 5)), ('answer', [100.0] * 20 + _path(100.0, [-v for v in _ap])), ('loop', [10.0] * 20 + _lp[1:])):
    Y_ += [dict(id='%s_%d' % (g_, k), role='tip', scope='track', unit='U_' + g_, subject='S_' + g_, pos={f + 1: (x, 0.0) for f, x in enumerate(xs_)}) for k in range(1, 6)]
    if g_ != 'search':
        Y_.append(dict(id=g_ + '_lesion', role='reference:lesion', scope='subject', unit='', subject='S_' + g_, pos={f: (0.0, 0.0) for f in range(21, len(xs_) + 1)}))
Y_.append(dict(id='square_1', role='tip', scope='track', unit='U_square', subject='S_square', pos={i + 1: p for i, p in enumerate([(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)])}))
_o = 'n18.optimal_pause_fraction'
expY += [_f('system_groups', _o + m, v, group='search') for m, v in (('.observed', 0.2), ('.mean_run', 4.0), ('.detection_rate_if_best', 4.0))] + [dict(landscape='system_curves', column='value', value=1 / 3, key=dict(metric=_o, group='search', epoch='all', lag=6))]
expY += [_f('system_groups', 'n19.' + m, v, group='answer', epoch='post', reference='lesion') for m, v in (('control_gain', 1.0), ('response_delay', 3.0), ('integral_feedback_signature.steady_share', 1 / _ap[-1]))]
expY += [_f('system_groups', 'n19.stability_margin.' + m, v, group='loop', epoch='post', reference='lesion') for m, v in (('loop_rate', 0.1), ('loop_delay', 1.5), ('phase', _m.pi / 2 - 0.15), ('gain', _m.pi / 0.3))]
expY += [dict(landscape='system_units', column='value', value=v, key=dict(subject_id='S_square', unit_id='U_square', epoch='all', metric='n21.coverage_persistent_homology.' + m)) for m, v in (('connecting_radius', 5.0), ('holes', 1), ('largest_hole_radius', 50 ** 0.5), ('largest_persistence', 50 ** 0.5 - 5), ('total_persistence', 50 ** 0.5 - 5))]
expY += [dict(landscape='system_holes', column=c, value=v, key=dict(subject_id='S_square', unit_id='U_square', epoch='all', rank=1)) for c, v in (('appears', 5.0), ('filled', 50 ** 0.5))]
write('systems', Y_, [dict(dataset_id='systems', event_id='E_' + g, name='lesion', scope='subject', scope_id='S_' + g, frame=21, reference_track_id=g + '_lesion', boundary_policy='exclude_crossing_step') for g in ('answer', 'loop')], expY, 'control, search and coverage', groups={'S_' + g: g for g in ('search', 'answer', 'loop', 'square')})
write('crowd', W_, [], expW, 'five cells whose tips move at constant speeds')
# a direction instead of a point: the reference lies a million units away on the line of the tips, whose steps 1, 2, 3, 2, 2 toward it repeat five times:
#   approach 2 per frame, every step straight toward it. No soma and no lesion: the levels that need one stay absent, and nothing stops.
_dir = [1.0, 2.0, 3.0, 2.0, 2.0] * 5
N_ = [dict(id='far', role='reference:direction', scope='subject', pos={f: (1e6, 0.0) for f in range(1, 27)})]
N_ += [dict(id='N_%d' % k, role='tip', scope='track', unit='U%d' % k, pos={f + 1: (x, 0.0) for f, x in enumerate(_path(float(k), _dir))}) for k in range(5)]
expN = E('N_0', 'all', 'direction', n6__approach_rate=2.0, n6__chemotactic_index=1.0, n6__forward_migration_index=1.0, n6__taxis_index=1.0)
write('direction', N_, [], expN, 'a direction given as a very distant reference')
write('straight', A, [], expA, 'straight outward walk')
#   tips alone, no reference of any kind: steps 1, 2, 3, 2, 2 along +x (mean 2, path 10 per round); everything that needs a reference is absent.
O_ = [dict(id='O_%d' % k, role='tip', scope='track', unit='U%d' % (k // 3), subject='S%d' % (1 + k // 3), pos={f + 1: (x, 5.0 * k) for f, x in enumerate(_path(float(k), _dir))}) for k in range(6)]
write('alone', O_, [], E('O_0', 'all', '', n3__mean_speed=2.0, n2__path_length=50.0, n2__straightness=1.0), 'tips without any reference', groups={'S1': 'G1', 'S2': 'G2'})
#   detection within 1 in the square |x| + |y| <= 2 whose corners the tip visits at 0, 1, 2, 3 (and again the first at 4): lattice of side 1/2.
_q = [((i + 0.5) / 2, (j + 0.5) / 2) for i in range(-6, 6) for j in range(-6, 6)]; _q = [p for p in _q if abs(p[0]) + abs(p[1]) <= 2]
_c = [(2, 0), (0, 2), (-2, 0), (0, -2)]; _t = [min([k for k, c in enumerate(_c) if (p[0] - c[0]) ** 2 + (p[1] - c[1]) ** 2 <= 1] + [4]) for p in _q]
expB += EL('declared_units', 'detection_time', sum(_t) / len(_t), unit_id='U1', epoch='all') + EL('declared_units', 'share_found', sum(v < 4 for v in _t) / len(_t), unit_id='U1', epoch='all') + EL('declared_units', 'targets', len(_t), unit_id='U1', epoch='all')
write('circle', B, [], expB, 'quarter turns about the reference', declared=dict(detection_radius=1))
write('gap', C, [], expC, 'one missing frame')
write('event', D, evD, expD, 'a reference that appears with an event')
write('classes', F, [], expF, 'zeros and radial classes')
# Four recordings with lattices of their own. S1 on 0.2: its soma makes steps of 0.2, 0, 0.2, 0, so v = (2 * 0.04 / 4) / (2 * 0.04) = 1/4 and the
#    share of zero steps by chance is (3/4)^2 = 0.5625. S2 on 0.5: steps 0.5, 0, 0, 0, 0, v = (0.25 / 5) / (2 * 0.25) = 1/10, share 0.81. Together, weighted
#    by steps: (4 * 0.5625 + 5 * 0.81) / 9 = 0.7. S3 is continuous (0). S4 never moves and sits on multiples of the smallest step of the data set, 0.2.
_u = lambda q, ks, y: {i + 1: (q * k, y) for i, k in enumerate(ks)}
LT_ = [dict(id='%s_soma' % s, role='reference:soma', scope='unit', unit='U_' + s, subject=s, pos=p) for s, p in (('S1', _u(0.2, [0, 1, 1, 2, 2], 0.4)), ('S2', _u(0.5, [0, 1, 1, 1, 1, 1], 1.0)))]
LT_ += [dict(id='%s_tip' % s, role='tip', scope='track', unit='U_' + s, subject=s, pos=p) for s, p in (('S1', _u(0.2, [10, 12, 13, 17, 18], 0.8)), ('S2', _u(0.5, [6, 8, 9, 13, 14, 20], 2.5)),
        ('S3', {f: (f * 2 ** 0.5, f * f * 3 ** 0.5) for f in range(1, 7)}), ('S4', {f: (0.6, 0.8) for f in range(1, 5)}))]
write('lattices', LT_, [], sum((EL('metrology', 'value', v, quantity='n0.recording_lattice', reference=s) for s, v in (('S1', 0.2), ('S2', 0.5), ('S3', 0.0), ('S4', 0.2))), [])
      + EL('metrology', 'value', 0.7, quantity='n0.reference_jitter.unmoved_by_chance', reference='soma') + EL('metrology', 'value', 0.2, quantity='n0.quantization_step', reference=''),
      'recordings with lattices of their own', groups={'S1': 'G1', 'S2': 'G1', 'S3': 'G2', 'S4': 'G2'})
# ============================== positions with z ==============================
# Quarter turns that climb: (2,0,0), (0,2,1), (-2,0,2), (0,-2,3), (2,0,4) about a soma at the origin.
#   every step is (+-2, +-2, 1), of length 3; two successive steps have the product 4 - 4 + 1 = 1, so the turning angle has the cosine 1/9.
#   path 12, net displacement 4 in 4 minutes. MSD at lags 1 to 4: 9, |(-4,0,2)|^2 = 20, |(-2,-2,3)|^2 = 17, 16.
#   centroid (0.4, 0, 2), mean squared position (12 + 8 + 30) / 5 = 10: gyration sqrt(10 - 0.16 - 4) = sqrt(5.84).
#   hull: the segment from the first to the last mark (length 4) with the marks between them, two tetrahedra of volume 1/3 * 4 * 4: 32/3.
#     faces: two through that segment, 1/2 * 4 * sqrt(8) each; two of 1/2 * |(4,0,8)| = 2 sqrt(5); two of 1/2 * |(4,8,8)| = 6.
#   about the soma p x p' = (0,-2,4), (4,-2,4), (4,6,4), (-8,6,4): mean (0,2,4), length sqrt(20); half of the sum has the length 2 sqrt(20).
#   r . (r' x r'') = 8, 16, 24, all positive. Seen through the objective x points right, y up and z away from the eye: these axes are left-handed
#   (right-handed ones have z toward the eye), so the climb is a left-handed screw and the index is -1. z rises by 1 per minute from 0 to 4: mean depth 2.
#   range to the soma from 2 to sqrt(20) in 4 minutes.
HX = [dict(id='H_soma', role='reference:soma', scope='unit', unit='U1', pos={f: (0.0, 0.0, 0.0) for f in range(1, 6)}),
      dict(id='H_tip', role='tip', scope='track', unit='U1', pos={1: (2.0, 0.0, 0.0), 2: (0.0, 2.0, 1.0), 3: (-2.0, 0.0, 2.0), 4: (0.0, -2.0, 3.0), 5: (2.0, 0.0, 4.0)})]
expH = (E('H_tip', 'all', '', n2__path_length=12.0, n2__net_displacement=4.0, n2__global_velocity=1.0, n2__straightness=1 / 3, n3__mean_speed=3.0, n3__speed_cv=0.0,
          n2__radius_of_gyration=5.84 ** 0.5, n2__convex_hull_volume=32 / 3, n2__convex_hull_area=8 * s2 + 4 * 5 ** 0.5 + 12, n21__tip_depth__mean=2.0, n21__tip_depth__rate=1.0)
        + E('H_tip', 'all', 'soma', n16__angular_momentum=20 ** 0.5, n16__signed_swept_area=2 * 20 ** 0.5, n16__handedness_index=-1.0, n6__approach_rate=-(20 ** 0.5 - 2) / 4)
        + sum((EC('H_tip', 'all', 'n5.msd', k, v) for k, v in ((1, 9.0), (2, 20.0), (3, 17.0), (4, 16.0))), []))
write('helix', HX, [], expH, 'positions with z: quarter turns that climb')
print('fixtures written:', sorted(os.listdir(os.path.join(HERE, 'fixtures', 'analytic'))))
