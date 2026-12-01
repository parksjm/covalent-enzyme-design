from pathlib import Path
import shutil
b=Path('/data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K')
old=b/'analysis/morning_representative_movie_20261130'; w=b/'analysis/expanded_movie_20261130_evening';w.mkdir()
for n in ['prepare.py','dispatch.py','finalize.py','movie_checks.py','export_native.py','test_neb_us_movie_loading.py']:
 shutil.copy2(old/n,w/n)
p=w/'prepare.py';t=p.read_text().replace('morning_latest_canonical_20261130/results','expanded_joint_collection_20261130/returned03/checkpoints/first_new_eligible_point_only')
t=t.replace('pool = np.load(FREEZE / "pool.npz")','pool = dict(np.load(FREEZE / "pool.npz"))\n    if "s_BGP" not in pool:\n        from nyl12_covalent.relay_pooled_estimator import make_projections\n        pool["s_BGP"] = make_projections(pool["q"], source["config"])["BGP"]["values"]',1)
a=t.index('        for proof in source["proofs"]:');e=t.index('            paths = [',a)
t=t[:a]+'''        for outer_proof in source["proofs"]:
            proof = outer_proof.get("native", outer_proof)
            if "native" in outer_proof:
                if proof["window"] != state["state_id"].split("/")[-1]:
                    continue
            elif proof["state_id"] != state["state_id"]:
                continue
'''+t[e:]
t=t.replace('    pool = np.load(FREEZE / "pool.npz")','    pool = dict(np.load(FREEZE / "pool.npz")))',1) if False else t
# Only selection's second pool load needs projection source.
t=t.replace('    pool = np.load(FREEZE / "pool.npz")','    pool = dict(np.load(FREEZE / "pool.npz")))',1) if False else t
t=t.replace('    pool = np.load(FREEZE / "pool.npz")','    from nyl12_covalent.relay_pooled_estimator import make_projections\n    source = json.loads((FREEZE / "canonical_sources.json").read_text())\n    pool = dict(np.load(FREEZE / "pool.npz"))\n    pool["s_BGP"] = make_projections(pool["q"], source["config"])["BGP"]["values"]')
p.write_text(t)
p=w/'dispatch.py';t=p.read_text().replace('(FREEZE.parent / "source/config.json")','(WORK.parent / "morning_latest_canonical_20261130/source/config.json")').replace('"BatchMode=yes"]','"BatchMode=yes", "-o", "IdentitiesOnly=yes"]').replace('/tmp/nyl12_representative_movie_20261130','/tmp/nyl12_expanded_movie_20261130_evening');p.write_text(t)
p=w/'finalize.py';t=p.read_text().replace('canonical174','expanded178').replace('151200','155200').replace('independent_histories=174','independent_histories=178').replace('174-history','178-history');p.write_text(t)
shutil.copy2(b/'analysis/expanded_joint_collection_20261130/returned03/checkpoints/first_new_eligible_point_only/acceptance.json',w/'frozen_checkpoint_acceptance.json')
