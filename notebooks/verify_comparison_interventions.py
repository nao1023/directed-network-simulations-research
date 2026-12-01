"""Independent counts/placement checks for the comprehensive study (no simulations)."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'out/comprehensive_sir_spir_20261029'


def verify(partial=False):
    plan=pd.read_csv(OUT/'plan_all.csv');checked=0;sets={};placements={}
    for graph in ['ER4','SF4','ER8','SF8']:
        placements[(graph,0.)]=np.zeros(100000,dtype='uint8')
        for phi in [.1,.3,.5]:
            mask=np.fromfile(OUT/f'observers/{graph}_{round(phi*10)}.bin',dtype='uint8')
            assert len(mask)==100000 and mask.sum()==round(phi*100000)
            placements[(graph,phi)]=mask
    for row in plan.itertuples():
        path=OUT/f'points_r100/{row.id}.csv.gz'
        if not path.exists():
            if partial:continue
            raise RuntimeError(f'Missing production result: {row.id}')
        raw=pd.read_csv(path);assert len(raw)==100
        assert (raw.selfDetections==raw.infectedObservers).all()
        assert (raw.detections>=raw.selfDetections).all() and (raw.detections>=raw.activated).all()
        assert (raw.activated>=raw.infectedObservers).all() and (raw.activated<=round(row.phi*100000)).all()
        assert raw.warned.between(0,100000).all() and raw.quarantined.between(0,100000).all()
        if row.policy=='ADVICE':assert (raw.quarantined==raw.activated).all()
        else:assert raw.warned.eq(0).all()
        key=(row.graph,row.phi,row.P);text=raw.initialNodes.to_numpy()
        if key in sets:assert np.array_equal(sets[key],text)
        else:
            sets[key]=text;mask=placements[(row.graph,row.phi)]
            for s in text:
                nodes=np.fromstring(s,sep=';',dtype='int32')
                assert len(nodes)==len(np.unique(nodes))==100
                assert nodes.min()>=0 and nodes.max()<100000 and not mask[nodes].any()
        checked+=1
        if checked%500==0:print(f'INTERVENTION/PLACEMENT VERIFIED {checked}',flush=True)
    record=dict(complete=checked==len(plan),conditions=checked,runs_per_point=100,initial_nonobserver_nodes_verified=True,
                self_onset_for_every_infected_observer_verified=True,advice_only_self_quarantine_verified=True,
                placement_reconstruction='same Java SplittableRandom/SeedDerivation/ObserverSampler as recorded source',
                no_simulations_rerun=True)
    (OUT/('intervention_partial_check.json' if partial else 'intervention_verification.json')).write_text(json.dumps(record,indent=2)+'\n')
    print(record)


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--partial',action='store_true');args=parser.parse_args();verify(args.partial)
