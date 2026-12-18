"""Explicit, separate Mac worker regression. Executes two synthetic searches."""
import json
import sys
from pathlib import Path
from verify_mac_study import worker


def check(app,folder):
    root = Path("examples/tutorial")
    folder.mkdir(exist_ok=False)
    plans=[]
    for pos in ("-4.000","-4.100"):
        def text(file):
            return (root/file).read_text().replace("-4.000",pos,1)
        job=dict(action="study_review",protein="pdb",suffix=".mol",coordinates=text("01-model.pdb"),
                 receptor=text("02-receptor.pdbqt"),ligand=text("03-ligand.mol"),center=[0,0,0],size=12)
        plan=worker(app,job)
        assert 'review' in plan, plan.get('error')
        plans.append(plan)
        if len(plans)==2:
            assert plans[0]['receptorSHA256']!=plan['receptorSHA256']
            for key in ['ligandPDBQTSHA256','ligandSHA256','vinaSHA256','settings','center','size']:
                assert plans[0][key]==plan[key],key
        result=worker(app,dict(job,action="study_dock",confirmed=True,review=plan['review']))
        assert result.get('poses') and result['review']['review']==plan['review'],result.get('error')
        raw=json.dumps(result,allow_nan=False)
        (folder/f'state-{len(plans)}.json').write_text(raw)
        restored=worker(app,dict(action='study_restore',saved=raw))
        assert restored['outputSHA256']==result['outputSHA256']
        print(len(plans),plan['review'],result['outputSHA256'],len(result['poses']))

if __name__=='__main__':
    check(sys.argv[1],Path(sys.argv[2]))
