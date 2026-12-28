"""NAVIGATOR-Ephemeris: kinematics of tracked points from canonical tables. Reference implementation in Python.

Written from spec/metrics.yaml.
"""
__version__ = '0.1.0rc3'
TRACK_METRICS = ['n0.gap_fraction', 'n0.track_completeness',
         'n2.path_length', 'n2.net_displacement', 'n2.global_velocity', 'n2.straightness', 'n2.amplitude', 'n2.radius_of_gyration',
         'n3.mean_speed', 'n3.median_speed', 'n3.speed_cv', 'n3.pause_fraction',
         'n4.zero_rate_fraction', 'n4.radial_persistence', 'n4.growth_velocity', 'n4.shrink_velocity',
         'n6.approach_rate', 'n6.chemotactic_index', 'n6.taxis_index',
         'n15.sign_test_drift', 'n15.increment_autocorrelation',

         'n2.tortuosity', 'n2.convex_hull_area', 'n2.convex_hull_perimeter', 'n2.outreach_ratio',
         'n3.fano_factor', 'n3.duty_cycle', 'n3.run_durations.mean', 'n3.pause_durations.mean', 'n3.time_irreversibility',
         'n4.state_occupancy.outward', 'n4.state_occupancy.inward', 'n4.catastrophe_frequency', 'n4.rescue_frequency',
         'n4.dwell_time_distribution.mean_outward', 'n4.dwell_time_distribution.mean_zero', 'n4.dwell_time_distribution.mean_inward',
         'n4.entropy_rate', 'n4.cycle_flux',
         'n5.drift_velocity', 'n5.msd.lag1', 'n5.anomalous_exponent', 'n5.velocity_autocorrelation.lag1',
         'n5.turning_angle_distribution.mean_cosine', 'n5.non_gaussian_parameter',
         'n6.forward_migration_index', 'n6.orthokinesis_index', 'n6.axis_projected_velocity', 'n6.off_axis_rate', 'n6.tug_of_war_index',
         'n15.record_count', 'n15.record_asymmetry', 'n15.record_count.expected_continuous', 'n15.arcsine_occupation', 'n15.time_of_maximum',
         'n15.sign_runs_test.z', 'n15.maximum_excursion',
         'n16.rotational_isotropy.resultant_length', 'n16.mirror_asymmetry', 'n16.angular_momentum', 'n16.winding_number',
         'n16.signed_swept_area', 'n16.handedness_index',

         'n2.sinuosity', 'n3.burstiness', 'n3.memory_coefficient', 'n3.autocorrelation_time', 'n3.permutation_entropy',
         'n15.hull_perimeter_ratio', 'n15.hull_area_ratio', 'n6.klinokinesis_index', 'n6.commitment_time', 'n20.peclet_number']
TRACK_METRICS += ['n4.transition_matrix.%s_to_%s' % (a, b) for a in ('outward', 'zero', 'inward') for b in ('outward', 'zero', 'inward')]
TRACK_METRICS += ['n18.search_efficiency', 'n18.revisit_rate', 'n12.response_gain', 'n12.response_latency']
TRACK_METRICS += ['n15.sign_runs_test.p', 'n15.adjusted_drift_test.t', 'n15.adjusted_drift_test.n_eff', 'n15.adjusted_drift_test.p', 'n15.survival_no_return.steps',
          'n15.survival_no_return', 'n15.record_count.p_signflip', 'n15.record_asymmetry.p_signflip', 'n15.maximum_excursion.p_signflip', 'n15.record_count.p_floor',
          'n6.angular_concentration', 'n6.angular_concentration.resultant_length', 'n6.angular_concentration.v_test_p']
TRACK_METRICS += ['n2.gyration_anisotropy', 'n5.generalized_diffusion_coefficient', 'n5.moment_scaling_spectrum.q1', 'n5.moment_scaling_spectrum.q2', 'n5.moment_scaling_spectrum.q4',
          'n3.spectral_slope', 'n3.hurst_exponent', 'n3.change_points.count', 'n3.change_points.first_time', 'n4.stationary_distribution.outward',
          'n4.stationary_distribution.zero', 'n4.stationary_distribution.inward', 'n4.semi_markov_memory', 'n11.predictive_information', 'n11.direction_fisher_information']
TRACK_METRICS += ['n2.path_fractal_dimension', 'n2.explored_area_rate', 'n5.persistence_time', 'n5.persistence_length', 'n17.bundle_persistence_length',
          'n20.persistence_number', 'n20.observation_deborah_number', 'n20.activity_ratio']
DISTRIBUTIONS = ['n5.displacement_distribution', 'n5.turning_angle_distribution', 'n0.gap_length_spectrum', 'n1.range_rate', 'n1.bearing_to_reference']
UNIT_METRICS = ['n9.active_protrusion_count', 'n9.protrusion_birth_rate', 'n9.protrusion_death_rate', 'n9.polarity_vector', 'n9.polarization_order',
              'n9.angular_coverage', 'n9.tip_cross_correlation', 'n9.synchrony_index', 'n9.extension_retraction_compensation', 'n9.soma_tip_coupling',
              'n10.territory_coverage', 'n10.full_surveillance_time']
FIELD_METRICS = ['n10.territory_overlap', 'n10.speed_spatial_autocorrelation', 'n10.velocity_divergence', 'n10.recruitment_front_speed']
CURVES = ['n5.msd', 'n5.velocity_autocorrelation']
