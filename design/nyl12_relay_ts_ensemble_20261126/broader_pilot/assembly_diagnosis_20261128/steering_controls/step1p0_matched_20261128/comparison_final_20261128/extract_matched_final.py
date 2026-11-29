from pathlib import Path
import csv,json,hashlib
from collections import Counter
from nyl12_covalent.af3_postprocess import read_atom_sites
from nyl12_covalent.ipsae2_prepare import physical_pairing
from nyl12_covalent.relay_any_amide import evaluate_model,load_graph
from nyl12_covalent.negative_amide_gate import evaluate_signed_amide_gate
root=Path.cwd();s=root/'design/nyl12_relay_ts_ensemble_20261126/broader_pilot/assembly_diagnosis_20261128/steering_controls/step1p0_matched_20261128';out=s/'comparison_final_20261128';cfg=json.loads((s/'design_config.json').read_text());template=json.loads(Path(cfg['amber_template']).read_text());rcfg=template['relaxation_config'];maps=json.loads((root/'design/nyl12_relay_ts_ensemble_20261126/broader_pilot/prediction_preparation/ligand_graph_manifest.json').read_text())['ligand_atom_maps']['boltz'];rows=[];summaries=[];rawall=[];pins={};rejects=[]
for candidate in ['WT','relay_prot101_03','relay_prot101_07']:
 for seed in (2026112801,2026112802):
  work=s/('WT_results' if candidate=='WT' else 'design_results')/f'{candidate}_seed_{seed}';progress=json.loads((work/'progression.json').read_text());valid=candidate!='relay_prot101_07'
  if valid:
   post=Path(progress['postprocess']) if 'postprocess' in progress else Path(progress['amber']['postprocess']);metrics=post/'case_postprocessing.json';data=json.loads(metrics.read_text());snapshots=data['snapshots'];nativepairpath=work/'amber/physical_pairing.json' if candidate!='WT' else None
   mapping=json.loads(nativepairpath.read_text())['physical_alpha_to_beta'] if nativepairpath else None
  else:
   chem_path=work/'chemistry_before.json';chem=json.loads(chem_path.read_text());native=Path(chem['input']);pair=physical_pairing(native,Path(template['canonical_adapter']));(out/f'07_seed_{seed}_protein_pairing_diagnostic.json').write_text(json.dumps(pair,indent=2)+'\n');mapping=pair['physical_pairs'];beta={b:'EFGH'[i] for i,(a,b) in enumerate(sorted(mapping.items()))};atoms={(beta.get(a.chain,a.chain),a.sequence,a.name):(a.element,a.xyz) for a in read_atom_sites(native)};measurement=evaluate_model(atoms,maps,load_graph(Path(rcfg['mol2'])));before=evaluate_signed_amide_gate(measurement['all_amide_site_rows'],target_phi_sign=1);snapshots={'before':{**before,'all_amide_site_rows':measurement['all_amide_site_rows']}};metrics=out/f'07_seed_{seed}_all48_raw_diagnostic.json';metrics.write_text(json.dumps(snapshots,indent=2)+'\n');rejects.append({'candidate':candidate,'actual_seed':seed,'native_cif':str(native),'native_cif_sha256':chem['input_sha256'],'reason_counts':chem['violation_counts'],'violation_count':chem['violation_count'],'actual_violating_atom_residue_examples':chem['violations'][:25],'violations_truncated':chem['violations_truncated'],'full_receipt':str(chem_path)});pins[str(chem_path)]=hashlib.sha256(chem_path.read_bytes()).hexdigest()
  before=snapshots['before'];after=snapshots.get('after');counts={}
  for label,snapshot in snapshots.items():
   rawall.append({'candidate':candidate,'actual_seed':seed,'snapshot':label,'chemically_valid_snapshot':valid,'rows':snapshot['all_amide_site_rows']})
   counts[label]={'assigned_positive_AB':snapshot['assigned_ab_count'] if valid else None,'assigned_tiers':dict(Counter(a['tier'] for a in snapshot['assigned'] if a is not None)) if valid else None,'all48_positive_AB_intrinsic':dict(Counter(a['tier'] for a in snapshot['all_amide_site_rows'] if a['tier'] in ['A','B'] and a['herschlag_phi']>0)) if valid else None}
  summary={'candidate':candidate,'actual_seed':seed,'native_chemistry_accepted':valid,'postMM_chemistry_accepted':progress['chemical_after_accepted'] if valid else None,'force_converged':progress['force_converged'] if valid else None,'RMS':progress.get('final_rms_gradient',progress.get('amber',{}).get('final_rms_gradient')) if valid else None,'counts':counts,'metric_path':str(metrics),'native_physical_pairing':mapping,'status':'MM_complete_physical_valid' if valid else 'native_chemistry_rejected_no_Amber'};summaries.append(summary)
  for index,site in enumerate(['AE','BF','CG','DH']):
   row={'candidate':candidate,'actual_seed':seed,'canonical_site':site,'native_chemistry_accepted':valid,'postMM_chemistry_accepted':summary['postMM_chemistry_accepted'],'force_converged':summary['force_converged'],'RMS':summary['RMS'],'status':summary['status'],'metric_path':str(metrics)}
   for label,snapshot in [('before',before),('after',after)]:
    assigned=snapshot['assigned'][index] if snapshot and valid else None
    selected=assigned if assigned is not None else min((a for a in snapshot['all_amide_site_rows'] if a['site']==site),key=lambda a:a['d1']) if snapshot else None
    row[f'{label}_gate_assignment']=json.dumps({'ligand':assigned['ligand'],'carbonyl_c':assigned['carbonyl_c'],'carbonyl_o':assigned['carbonyl_o'],'leaving_n':assigned['leaving_n']},sort_keys=True) if assigned else None
    row[f'{label}_Tier']=assigned['tier'] if assigned else 'unassigned' if snapshot else 'N/A'
    row[f'{label}_diagnostic_nearest_tier']=selected['tier'] if selected and not assigned else None
    row[f'{label}_selection']='positive_phi_AB_assignment' if assigned else 'closest_d1_among_all48_DIAGNOSTIC_ONLY' if snapshot else 'N/A_no_Amber'
    for target,source in [('ligand','ligand'),('carbonyl_c','carbonyl_c'),('phi_deg','herschlag_phi'),('d1_A','d1'),('d2_A','d2'),('d3_A','d3'),('BD_deg','a_bd')]:row[f'{label}_{target}']=selected[source] if selected else None
    row[f'{label}_positive_phi']=selected['herschlag_phi']>0 if selected else None
   rows.append(row)
  pins[str(work/'progression.json')]=hashlib.sha256((work/'progression.json').read_bytes()).hexdigest();pins[str(metrics)]=hashlib.sha256(metrics.read_bytes()).hexdigest()
assert len(rows)==24
(out/'four_site_comparison.json').write_text(json.dumps(rows,indent=2)+'\n');(out/'case_summary.json').write_text(json.dumps({'cases':summaries,'source_sha256':pins},indent=2)+'\n');(out/'07_native_chemistry_rejections.json').write_text(json.dumps(rejects,indent=2)+'\n');(out/'all48_evidence.json').write_text(json.dumps(rawall,indent=2)+'\n')
with (out/'four_site_comparison.csv').open('w') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
for a in summaries:print(a['candidate'],a['actual_seed'],'RMS',a['RMS'],'counts',a['counts'])
