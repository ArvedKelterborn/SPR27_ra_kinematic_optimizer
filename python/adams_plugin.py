import Adams

MODELL = 'ASS_SPR_rear_axle_v30_opti_v1'
HP = '.' + MODELL + '.SPR_rear_axle_v30_opti_v1.ground.hpl_'

# Signalname: (Ergebnissatz, Komponente)
SIGNALE = {
    'hub':        ('testrig.wheel_travel', 'vertical_left'),
    'sturz':      ('testrig.camber_angle', 'left'),
    'spur':       ('testrig.toe_angle', 'left'),
    'b':          ('roll_center_location', 'lateral_to_left_patch'),
    'wz_z':       ('roll_center_location', 'vertical'),
    'anti_squat': ('testrig.anti_squat_acceleration', 'left'),
    'anti_lift':  ('testrig.anti_lift_braking', 'left'),
    'daempfer':   ('dal_ride_damper_data', 'displacement_rear'),
}


def hardpoint_setzen(name, p):
    Adams.execute_cmd('acar standard_interface hardpoint hardpoint=%s%s location=%.4f, %.4f, %.4f symmetric=yes'
                      % (HP, name, p[0], p[1], p[2]))


def analyse_starten(prefix, hub=30.0, nsteps=60):
    Adams.execute_cmd('acar analysis suspension parallel_travel submit analysis_mode="interactive"'
                      ' assembly=.' + MODELL +
                      ' bump_disp=%.1f rebound_disp=%.1f nsteps=%d' % (hub, -hub, nsteps) +
                      ' load_results=yes log_file=yes'
                      ' output_prefix="' + prefix + '" output_suffix="parallel_travel"'
                      ' stat_steer_pos=0.0 steering_input="angle" variant="default"'
                      ' vertical_input="wheel_center_height" vertical_setup="wheel_center_height"'
                      ' vertical_type="absolute" wheel_fixed_height=0.0')


def ergebnisse_lesen(prefix):
    ana = Adams.Models[MODELL].Analyses[prefix + '_parallel_travel']
    sig = {}
    for name, (satz, komp) in SIGNALE.items():
        sig[name] = list(ana.results[satz][komp].values)
    return sig


def adams_lauf(punkte, prefix):
    # punkte: {'lca_front': (x, y, z), ...} in Adams-Koordinaten, linke Seite
    for name, p in punkte.items():
        hardpoint_setzen(name, p)
    analyse_starten(prefix)
    return ergebnisse_lesen(prefix)
