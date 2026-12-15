"""
Zbox,NN computation module for ECI_02 manuscript.

Computes the retained-box partition function Zbox,NN(k,T) = sum_b exp[-dG_NN(b,T)/RT]
over contiguous retained paired boxes of length >= k within each retained island.

Uses SantaLucia 2004 unified nearest-neighbor parameters.
"""

import numpy as np
import pandas as pd
import json

# ============================================================================
# SantaLucia 2004 Unified NN Parameters (Table 1 in the paper)
# ΔG°37 in kcal/mol, ΔH° in kcal/mol, ΔS° in cal/(mol·K)
# Sequence notation: 5'-XY-3' / 3'-X'Y'-5' where the pair is written as top/bottom
# ============================================================================
NN_PARAMS = {
    # Watson-Crick NN pairs (5'->3' top / 3'->5' bottom)
    'AA': {'dG37': -1.00, 'dH': -7.9, 'dS': -22.2},
    'AT': {'dG37': -0.88, 'dH': -7.2, 'dS': -20.4},
    'TA': {'dG37': -0.58, 'dH': -6.0, 'dS': -16.9},
    'CA': {'dG37': -1.45, 'dH': -8.5, 'dS': -22.7},
    'GT': {'dG37': -1.44, 'dH': -8.4, 'dS': -22.4},
    'CT': {'dG37': -1.28, 'dH': -7.8, 'dS': -21.0},
    'GA': {'dG37': -1.30, 'dH': -8.2, 'dS': -22.2},
    'CG': {'dG37': -2.17, 'dH': -10.6, 'dS': -27.2},
    'GC': {'dG37': -2.24, 'dH': -9.8, 'dS': -24.4},
    'GG': {'dG37': -1.84, 'dH': -8.0, 'dS': -19.9},
}

# Initiation parameters
INIT_GC = {'dG37': 1.03, 'dH': 0.1, 'dS': -2.8}  # terminal G·C
INIT_AT = {'dG37': 0.98, 'dH': 2.3, 'dS': 4.1}    # terminal A·T

R_GAS = 1.987  # cal/(mol·K)

# Symmetry correction (for self-complementary sequences)
# We skip this since our probes are not self-complementary


def get_nn_key(seq_top, i):
    """Get the NN key for position i (0-indexed) in the top strand.
    The key is the 2-letter sequence of consecutive bases."""
    return seq_top[i:i+2].upper()


def compute_box_dG(box_seq, temperature_C=37, salt_mM=1000):
    """
    Compute the NN free energy of a contiguous matched box (perfect duplex segment).
    
    Parameters:
    - box_seq: the sequence of the box (top strand, 5'->3'), length >= 1
    - temperature_C: temperature in Celsius
    - salt_mM: Na+ concentration in mM
    
    Returns: ΔG in kcal/mol at the specified temperature and salt
    """
    if len(box_seq) < 2:
        # Single base pair: only initiation
        base = box_seq[0].upper()
        init = INIT_GC if base in 'GC' else INIT_AT
        dG = init['dG37']
    else:
        # Sum NN parameters for consecutive base pairs
        dG37 = 0.0
        dH = 0.0
        dS = 0.0
        
        # Initiation at 5' end
        base5 = box_seq[0].upper()
        init5 = INIT_GC if base5 in 'GC' else INIT_AT
        dG37 += init5['dG37']
        dH += init5['dH']
        dS += init5['dS']
        
        # Initiation at 3' end
        base3 = box_seq[-1].upper()
        init3 = INIT_GC if base3 in 'GC' else INIT_AT
        dG37 += init3['dG37']
        dH += init3['dH']
        dS += init3['dS']
        
        # NN steps
        for i in range(len(box_seq) - 1):
            key = get_nn_key(box_seq, i)
            if key in NN_PARAMS:
                dG37 += NN_PARAMS[key]['dG37']
                dH += NN_PARAMS[key]['dH']
                dS += NN_PARAMS[key]['dS']
            else:
                # Try reverse complement
                rc_key = key[1] + key[0]
                rc_map = {'AA': 'TT', 'AT': 'AT', 'TA': 'TA', 'CA': 'TG',
                         'GT': 'AC', 'CT': 'AG', 'GA': 'TC', 'CG': 'CG',
                         'GC': 'GC', 'GG': 'CC'}
                if key in rc_map and rc_map[key] in NN_PARAMS:
                    dG37 += NN_PARAMS[rc_map[key]]['dG37']
                    dH += NN_PARAMS[rc_map[key]]['dH']
                    dS += NN_PARAMS[rc_map[key]]['dS']
                else:
                    # Fallback: use average
                    dG37 += -1.30
                    dH += -8.0
                    dS += -22.0
    
    # Temperature correction: ΔG(T) = ΔH° - T·ΔS°
    # ΔH in kcal/mol, ΔS in cal/(mol·K) -> convert to kcal
    T_kelvin = temperature_C + 273.15
    dG_T = dH - T_kelvin * dS / 1000.0
    
    # Salt correction (Owczarzy 2008, simplified for [Na+] >= 0.1M)
    # ΔG_salt = -0.114 * (N-1) * ln([Na+]) per nucleotide
    # where N is the number of phosphates = len(box_seq)
    # This is a simplified version; the full Owczarzy model is more complex
    N_phosphates = max(len(box_seq) - 1, 1)
    Na_M = salt_mM / 1000.0
    if Na_M > 0:
        # SantaLucia 1998 salt correction for entropy
        # ΔS_salt = 0.368 * (N-1) * ln([Na+])
        dS_salt = 0.368 * N_phosphates * np.log(Na_M)
        dG_salt = -T_kelvin * dS_salt / 1000.0
        dG_T += dG_salt
    
    return dG_T


def identify_retained_islands(probe_seq, target_seq, threshold=2):
    """
    Identify retained islands in a probe-target alignment.
    
    The probe and the PM (perfect-match) reference probe are on the SAME strand.
    A position is "matched" if the probe base equals the PM reference base at that
    position (i.e., the probe forms a Watson-Crick pair with the target there).
    A position is "mismatched" if they differ.
    
    A retained island is a run of matches, with edge correction:
    c_i = max(0, L_i - e_i) where e_i = number of mismatch-exposed edges.
    Only islands with c_i >= threshold are retained.
    
    Returns: list of dicts with {start, end, length, edges, retained_core, box_seq}
    """
    probe_seq = probe_seq.lower()
    target_seq = target_seq.lower()
    
    # Find matched positions (probe base == PM reference base = Watson-Crick match to target)
    matches = []
    for i in range(len(probe_seq)):
        target_base = target_seq[i] if i < len(target_seq) else 'n'
        probe_base = probe_seq[i]
        if probe_base == target_base:
            matches.append(True)
        else:
            matches.append(False)
    
    # Find islands of consecutive matches
    islands = []
    start = None
    for i in range(len(matches)):
        if matches[i]:
            if start is None:
                start = i
        else:
            if start is not None:
                islands.append((start, i - 1))
                start = None
    if start is not None:
        islands.append((start, len(matches) - 1))
    
    # Apply edge correction and threshold filter
    retained_islands = []
    L = len(probe_seq)
    for s, e in islands:
        length = e - s + 1
        # Count mismatch-exposed edges
        edges = 0
        if s > 0:  # island doesn't start at position 0 -> has a mismatch before it
            edges += 1
        if e < L - 1:  # island doesn't end at the last position -> has a mismatch after it
            edges += 1
        retained_core = max(0, length - edges)
        
        if retained_core >= threshold:
            box_seq = probe_seq[s:e+1]
            retained_islands.append({
                'start': s + 1,  # 1-indexed
                'end': e + 1,
                'length': length,
                'edges': edges,
                'retained_core': retained_core,
                'box_seq': box_seq
            })
    
    return retained_islands


def compute_S_ECI(retained_islands):
    """Compute S_ECI = sum of retained_core^2"""
    return sum(island['retained_core']**2 for island in retained_islands)


def compute_Zbox_NN(retained_islands, temperature_C=68, salt_mM=1000, threshold=2, RT=None):
    """
    Compute Zbox,NN = sum_b exp[-dG_NN(b,T)/RT] over retained boxes.
    
    For each retained island, the box is the full island sequence.
    The NN free energy is computed for the perfect duplex segment.
    
    Zbox,NN = sum over retained islands of exp[-dG_NN(box)/RT]
    """
    if RT is None:
        T_kelvin = temperature_C + 273.15
        RT = R_GAS * T_kelvin / 1000.0  # kcal/mol
    
    Z = 0.0
    for island in retained_islands:
        box_seq = island['box_seq']
        dG = compute_box_dG(box_seq, temperature_C, salt_mM)
        # exp[-dG/RT] — dG is negative (stabilizing), so this is > 1
        z_b = np.exp(-dG / RT)
        Z += z_b
    
    return Z


def compute_all_scores(probe_seq, mt_target_seq, wt_target_seq, 
                       temperature_C=68, salt_mM=1000, threshold=2, probe_len=17):
    """
    Compute S_ECI and Zbox,NN for a probe against both MT and WT targets.
    
    Returns: dict with S_ECI_MT, S_ECI_WT, ECI_ratio, Zbox_MT, Zbox_WT, Zbox_ratio
    """
    # Against MT target (probe has only intentional MM, not SNV)
    islands_mt = identify_retained_islands(probe_seq, mt_target_seq, threshold)
    S_ECI_MT = compute_S_ECI(islands_mt)
    Zbox_MT = compute_Zbox_NN(islands_mt, temperature_C, salt_mM, threshold)
    
    # Against WT target (probe has intentional MM + SNV)
    islands_wt = identify_retained_islands(probe_seq, wt_target_seq, threshold)
    S_ECI_WT = compute_S_ECI(islands_wt)
    Zbox_WT = compute_Zbox_NN(islands_wt, temperature_C, salt_mM, threshold)
    
    # Ratios (selectivity predictions)
    ECI_ratio = S_ECI_MT / S_ECI_WT if S_ECI_WT > 0 else float('inf')
    Zbox_ratio = Zbox_MT / Zbox_WT if Zbox_WT > 0 else float('inf')
    
    return {
        'S_ECI_MT': S_ECI_MT,
        'S_ECI_WT': S_ECI_WT,
        'ECI_ratio': ECI_ratio,
        'Zbox_MT': Zbox_MT,
        'Zbox_WT': Zbox_WT,
        'Zbox_ratio': Zbox_ratio,
        'n_islands_MT': len(islands_mt),
        'n_islands_WT': len(islands_wt),
        'islands_MT': islands_mt,
        'islands_WT': islands_wt
    }


def get_target_sequences(raw_df):
    """
    Extract MT and WT target sequences for each scaffold (SNV_position)
    from the raw data file.
    
    MT PM probe = exact complement of MT target
    WT PM probe = exact complement of WT target
    """
    mt_pm = raw_df[raw_df['Probe_type'] == 'MT Probes'].drop_duplicates(subset=['Sequence', 'SNV_position'])
    wt_pm = raw_df[raw_df['Probe_type'] == 'WT Probes'].drop_duplicates(subset=['Sequence', 'SNV_position'])
    
    targets = {}
    for _, row in mt_pm.iterrows():
        snv_pos = row['SNV_position']
        targets[snv_pos] = {'mt_probe': row['Sequence'].lower()}
    for _, row in wt_pm.iterrows():
        snv_pos = row['SNV_position']
        if snv_pos in targets:
            targets[snv_pos]['wt_probe'] = row['Sequence'].lower()
    
    # The target sequence is the reverse complement of the probe
    # But for alignment purposes, we just need to know which positions match
    # The probe IS the complement of the target, so:
    # - MT PM probe complements MT target perfectly
    # - WT PM probe complements WT target perfectly
    # - A mismatched probe has the same sequence as a PM probe but with substitutions
    
    # For our alignment, we compare the probe to the PM probe:
    # - vs MT: probe vs MT_PM (mismatches = intentional MM positions)
    # - vs WT: probe vs WT_PM (mismatches = intentional MM + SNV position)
    
    return targets


def compute_for_target(raw_df, target_name, temperature_C, salt_mM, threshold=2):
    """
    Compute S_ECI and Zbox,NN for all probes in a target dataset.
    """
    # Get target sequences (PM probes) for each scaffold
    targets = get_target_sequences(raw_df)
    
    # Get unique probes (one row per probe, with best condition)
    # Filter to the specified condition
    condition_df = raw_df[
        (raw_df['Temperature'] == f'{temperature_C}°C') & 
        (raw_df['Salt'] == salt_mM)
    ]
    
    # For MT/WT ratio computation, we need 100/0 and 0/100 conditions
    e_mt = condition_df[condition_df['MT'] == 100]
    e_wt = condition_df[condition_df['WT'] == 100]
    
    # Summarise per probe
    mt_summary = e_mt.groupby([
        'Position_of_the_substitution', 'Subsitution_type', 'Probe_type',
        'SNV_position', 'Sequence', 'Probe_ID'
    ]).agg(mean_MT=('MT_normalised_counts', 'mean')).reset_index()
    
    wt_summary = e_wt.groupby([
        'Position_of_the_substitution', 'Subsitution_type', 'Probe_type',
        'SNV_position', 'Sequence', 'Probe_ID'
    ]).agg(mean_WT=('WT_normalised_counts', 'mean')).reset_index()
    
    ratio_df = mt_summary.merge(wt_summary, on=[
        'Position_of_the_substitution', 'Subsitution_type', 'Probe_type',
        'SNV_position', 'Sequence', 'Probe_ID'
    ])
    
    ratio_df['selectivity_ratio'] = ratio_df['mean_MT'] / ratio_df['mean_WT']
    R = 1.987
    T_kelvin = temperature_C + 273.15
    ratio_df['DDG'] = np.log(ratio_df['selectivity_ratio']) * R * T_kelvin / 1000.0
    
    # Compute scores for each probe
    results = []
    for _, row in ratio_df.iterrows():
        snv_pos = row['SNV_position']
        probe_seq = row['Sequence'].lower()
        
        if snv_pos not in targets:
            continue
        
        mt_pm_seq = targets[snv_pos]['mt_probe']
        wt_pm_seq = targets[snv_pos]['wt_probe']
        
        scores = compute_all_scores(
            probe_seq, mt_pm_seq, wt_pm_seq,
            temperature_C=temperature_C, salt_mM=salt_mM, threshold=threshold
        )
        
        results.append({
            'Probe_ID': row['Probe_ID'],
            'Sequence': row['Sequence'],
            'Probe_type': row['Probe_type'],
            'SNV_position': snv_pos,
            'Position_of_the_substitution': row['Position_of_the_substitution'],
            'Subsitution_type': row['Subsitution_type'],
            'selectivity_ratio': row['selectivity_ratio'],
            'DDG': row['DDG'],
            'S_ECI_MT': scores['S_ECI_MT'],
            'S_ECI_WT': scores['S_ECI_WT'],
            'ECI_ratio': scores['ECI_ratio'],
            'Zbox_MT': scores['Zbox_MT'],
            'Zbox_WT': scores['Zbox_WT'],
            'Zbox_ratio': scores['Zbox_ratio'],
            'n_islands_MT': scores['n_islands_MT'],
            'n_islands_WT': scores['n_islands_WT'],
        })
    
    return pd.DataFrame(results)


if __name__ == '__main__':
    # Quick test
    print("Testing Zbox,NN computation...")
    
    # Test with a simple case: 17-mer perfect match
    probe = 'ctcttgcctacgccaca'  # KRAS MT PM, SNV at pos 17
    mt_target = 'ctcttgcctacgccaca'  # same as probe (PM)
    wt_target = 'ctcttgcctacgccacc'  # differs at pos 16 (0-indexed)
    
    scores = compute_all_scores(probe, mt_target, wt_target, 
                                temperature_C=68, salt_mM=1000, threshold=2)
    print(f"  MT PM probe vs MT target:")
    print(f"    S_ECI_MT = {scores['S_ECI_MT']}")
    print(f"    Zbox_MT = {scores['Zbox_MT']:.4f}")
    print(f"    n_islands_MT = {scores['n_islands_MT']}")
    print(f"    islands_MT = {scores['islands_MT']}")
    print(f"  vs WT target:")
    print(f"    S_ECI_WT = {scores['S_ECI_WT']}")
    print(f"    Zbox_WT = {scores['Zbox_WT']:.4f}")
    print(f"    n_islands_WT = {scores['n_islands_WT']}")
    print(f"    islands_WT = {scores['islands_WT']}")
    print(f"  Ratios:")
    print(f"    ECI_ratio = {scores['ECI_ratio']:.4f}")
    print(f"    Zbox_ratio = {scores['Zbox_ratio']:.4f}")
