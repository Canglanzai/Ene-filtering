import json
from pathlib import Path
import pandas as pd

RECEPTORS = [
    'mHaHex74','HaHex74','qcp02393','qda57562','cai9392428','sjn28027','sst03393',
    'wp019179375','wp056309025','wp169580883','wp292835381','wp336398343',
    'wp343234222','wp400850568','wp415125552'
]
ROOT = Path('results/Hex_GlcNAc2')

summary = []
for rec in RECEPTORS:
    round_dir = ROOT / rec / 'round_iter80'
    if not round_dir.exists():
        continue
    attempts = sorted(round_dir.glob('attempt??'))
    best_row = None
    best_diff = float('inf')
    flag_round_counts = {
        'flag_d1': 0,
        'flag_c2o_c1': 0,
        'flag_angle_Glu': 0,
        'energy_flag': 0,
    }
    combo_round_counts = {
        'geom': 0,
        'geom_energy': 0,
        'all_flags': 0,
    }
    for attempt in attempts:
        metrics_path = attempt / rec / 'round1' / 'first_dock_metrics.csv'
        if not metrics_path.exists():
            continue
        df = pd.read_csv(metrics_path)
        if df.empty:
            continue
        # update round-level hits (at least one pose in this attempt)
        for flag in flag_round_counts:
            if flag in df.columns and (df[flag] >= 1).any():
                flag_round_counts[flag] += 1
        if {'flag_d1','flag_c2o_c1','flag_angle_Glu'}.issubset(df.columns):
            geom_mask = (df[['flag_d1','flag_c2o_c1','flag_angle_Glu']] >= 1).all(axis=1)
            if geom_mask.any():
                combo_round_counts['geom'] += 1
            if 'energy_flag' in df.columns:
                if (geom_mask & (df['energy_flag'] >= 1)).any():
                    combo_round_counts['geom_energy'] += 1
        if {'flag_d1','flag_c2o_c1','flag_angle_Glu','energy_flag'}.issubset(df.columns):
            all_mask = (df[['flag_d1','flag_c2o_c1','flag_angle_Glu','energy_flag']] >= 1).all(axis=1)
            if all_mask.any():
                combo_round_counts['all_flags'] += 1
        # evaluate best pose in this attempt
        if {'d1','d_C2O_C1','angle_Glu','binding_energy'}.issubset(df.columns):
            df = df.copy()
            def interval_diff(val, lo, hi):
                if pd.isna(val):
                    return float('inf')
                if val < lo:
                    return lo - val
                if val > hi:
                    return val - hi
                return 0.0
            df['d1_diff'] = df['d1'].apply(lambda v: interval_diff(v, 2.8, 3.5))
            df['d_C2O_C1_diff'] = df['d_C2O_C1'].apply(lambda v: interval_diff(v, 2.5, 3.0))
            df['angle_Glu_diff'] = df['angle_Glu'].apply(lambda v: interval_diff(v, 110.0, 170.0))
            df['energy_diff'] = df['binding_energy'].apply(lambda v: 0.0 if pd.isna(v) or v <= -6.0 else v - (-6.0))
            df['total_diff'] = df[['d1_diff','d_C2O_C1_diff','angle_Glu_diff','energy_diff']].replace([pd.NA], float('inf')).sum(axis=1)
            local_best = df.loc[df['total_diff'].idxmin()].to_dict()
            local_diff = float(local_best['total_diff'])
            if local_diff < best_diff:
                best_diff = local_diff
                local_best['attempt'] = attempt.name
                best_row = local_best
    if best_row is None:
        continue
    summary.append({
        'receptor': rec,
        'attempt': best_row.get('attempt'),
        'pose': best_row.get('pose'),
        'total_diff': round(best_diff, 3),
        'd1': None if pd.isna(best_row.get('d1')) else round(float(best_row['d1']), 3),
        'd_C2O_C1': None if pd.isna(best_row.get('d_C2O_C1')) else round(float(best_row['d_C2O_C1']), 3),
        'angle_Glu': None if pd.isna(best_row.get('angle_Glu')) else round(float(best_row['angle_Glu']), 3),
        'binding_energy': None if pd.isna(best_row.get('binding_energy')) else round(float(best_row['binding_energy']), 3),
        'flag_d1_rounds': flag_round_counts['flag_d1'],
        'flag_c2o_c1_rounds': flag_round_counts['flag_c2o_c1'],
        'flag_angle_Glu_rounds': flag_round_counts['flag_angle_Glu'],
        'energy_flag_rounds': flag_round_counts['energy_flag'],
        'geom_rounds': combo_round_counts['geom'],
        'geom_energy_rounds': combo_round_counts['geom_energy'],
        'all_flags_rounds': combo_round_counts['all_flags'],
        'attempts_total': len(attempts),
    })

Path('round_iter80_summary.json').write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding='utf-8')
