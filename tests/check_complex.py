"""Opt-in synthetic workflow checks. Runs short CPU minimization and dynamics."""
import base64
import io
import json
from copy import deepcopy
import unittest
import numpy as np
from chemflow.dynamics import refinement as lab
from chemflow.dynamics.complexes import attach


def artificial_pair():
    # Two fictitious OH groups. Arbitrary nonzero parameters test only file transport.
    blocks=[]
    def add(name,values,fmt='10I8'):
        cols,form={'10I8':(10,'8d'),'5E16.8':(5,'16.8E'),'20a4':(20,'<4s')}[fmt]
        lines=[''.join(format(v,form) for v in values[i:i+cols]) for i in range(0,len(values),cols)]
        blocks.append('%FLAG '+name+'\n%FORMAT('+fmt+')\n'+'\n'.join(lines)+'\n')
    add('POINTERS',[4,1,2,0,0,0,0,0,0,0,4,2,0,0,0,1,0,0,1,0,0,0,0,0,0,0,0,0,2,0,0])
    add('ATOM_NAME',['O','H','O','H'],'20a4')
    add('CHARGE',[-1.,1.,-1.,1.],'5E16.8')
    add('ATOMIC_NUMBER',[8,1,8,1])
    add('MASS',[16.,1.,16.,1.],'5E16.8')
    add('ATOM_TYPE_INDEX',[1]*4)
    add('AMBER_ATOM_TYPE',['OH']*4,'20a4')
    add('NUMBER_EXCLUDED_ATOMS',[1]*4)
    add('NONBONDED_PARM_INDEX',[1])
    add('RESIDUE_LABEL',['TST','LIG'],'20a4')
    add('RESIDUE_POINTER',[1,3])
    add('BOND_FORCE_CONSTANT',[450.],'5E16.8')
    add('BOND_EQUIL_VALUE',[1.],'5E16.8')
    for key in ['ANGLE_FORCE_CONSTANT','ANGLE_EQUIL_VALUE','DIHEDRAL_FORCE_CONSTANT','DIHEDRAL_PERIODICITY','DIHEDRAL_PHASE','HBOND_ACOEF','HBOND_BCOEF','HBCUT']:
        add(key,[],'5E16.8')
    add('SOLTY',[0.],'5E16.8')
    add('LENNARD_JONES_ACOEF',[10000.],'5E16.8')
    add('LENNARD_JONES_BCOEF',[10.],'5E16.8')
    add('BONDS_INC_HYDROGEN',[0,3,1,6,9,1])
    for key in ['BONDS_WITHOUT_HYDROGEN','ANGLES_INC_HYDROGEN','ANGLES_WITHOUT_HYDROGEN','DIHEDRALS_INC_HYDROGEN','DIHEDRALS_WITHOUT_HYDROGEN']:
        add(key,[])
    add('EXCLUDED_ATOMS_LIST',[2,0,4,0])
    xyz='synthetic\n     4\n'+''.join(''.join(f'{v:12.7f}' for v in row)+'\n' for row in
        ([0.,0.,0.,1.,0.,0.],[4.,0.,0.,5.,0.,0.]))
    return dict(source='synthetic',confirmed=True,reviewed=True,ligand='LIG',coordinates=xyz,
        topology='%VERSION  VERSION_STAMP = V0001.000\n'+''.join(blocks),
        mapping=[dict(id='A:1:O',residue='TST',name='O',element='O',ligand=False,xyz=[0,0,0]),
                 dict(id='L:1:O',element='O',ligand=True,xyz=[4,0,0])])


class Combined(unittest.TestCase):
    def setUp(self):
        self.worker=lab.Session()
        self.job=dict(v=1,op='open',seq=1,sid='test',kind='helix')
        self.doc=self.worker.accept(self.job)
        self.req=dict(seq=2,op='minimize',sid='test',v=1,confirmed=True,mode='side',mobile=[],
                      base=self.doc['original'],revision=self.doc['revision'],ids=[next(i for i,a in
                      enumerate(self.doc['topology']['atoms']) if a['id']=='B:2:SG')],delta=[.6,-.3,0.],k=2000)
    def test_amber_reader_and_mapping(self):
        job=artificial_pair()
        doc,(_,info)=attach(job)
        self.assertEqual(doc['topology']['split'],2)
        self.assertEqual(doc['topology']['atoms'][2]['origin'],'L:1:O')
        self.assertEqual(len(info['partialCharges_e']),4)
        for override in [dict(confirmed=False),dict(reviewed=False),dict(source="8P0T"),dict(ligand='X5C'),
                         dict(mapping=job['mapping'][:1]),dict(ligand="other")]:
            self.assertRaises(ValueError,attach,dict(job,**override))
        job['mapping'][0]['xyz'][0]=.3
        self.assertRaises(ValueError,attach,job)
    def test_pipeline(self):
        doc=deepcopy(self.doc)
        received=[]
        self.worker.emit=received.append
        first=self.worker.accept(self.req)
        self.assertTrue(first['converged'])
        self.assertGreater(len(received),3)
        self.assertTrue(first['pairTerms'])
        self.assertEqual(self.worker.doc,doc)
        second=self.worker.accept(dict(self.req,seq=3,base=first['frame'],k=0))
        self.assertTrue(second['converged'])
        md=dict(self.req,seq=4,op='md',base=second['frame'],k=0,temperature=298,steps=100,seed=101)
        result=self.worker.accept(md)
        self.assertEqual(result['samples'][-1]['step'],100)
        self.assertEqual(result['tug'],0.)
        self.assertIn('hydrogen',result['occupancy'])
        replicate=self.worker.accept(dict(md,seq=5,seed=102))
        self.assertNotEqual(replicate['frame'],result['frame'])
        self.assertEqual(len(replicate['events']),3)
        for r in (first,second,result):
            xyz=np.array([np.frombuffer(base64.b64decode(row['positions']),dtype='<f4').reshape(-1,3) for row in r['samples']])
            np.testing.assert_allclose(xyz[0],r['start'],atol=1e-5)
            np.testing.assert_allclose(xyz[-1],r['xyz'],atol=1e-5)
            self.assertLessEqual(len(xyz),121)
            self.assertGreater(np.std(xyz,axis=0).max(),.00001)
            self.assertAlmostEqual(r['total'],r['physical']+r['boundary']+r['tug'],places=3)
            record=dict(schema='oxiranyl-refinement/1',revision=doc['revision'],original=doc['original'],
                        kind="helix",result=r,exportedBy={})
            saved=lab.Session().accept(dict(self.job,op="replay",record=record))
            self.assertEqual(saved['replay']['sha256'],r['sha256'])
            r['samples'][0]['energy']+=1
            self.assertRaises(ValueError,lab.Session().accept,dict(self.job,op='replay',record=record))

    def test_physical_time_requires_released_parent(self):
        self.assertRaises(ValueError,self.worker.accept,dict(self.req,op='md',k=0,steps=50,seed=101,temperature=298))

    def test_rigid_branch_archive(self):
        r=self.worker.accept(dict(self.req,mode='rigid'))
        split=self.doc['topology']['split']
        np.testing.assert_allclose(np.array(r['xyz'])[:split],np.array(self.doc['xyz'])[:split],atol=1e-5)
        second=self.worker.accept(dict(self.req,seq=3,mode='free'))
        nodes=[dict(parent=0,result=v) for v in (r,second)]
        record=dict(schema='oxiranyl-branches/1',kind='helix',revision=self.doc['revision'],original=self.doc['original'],
                    nodes=nodes,selected=1,exportedBy={})
        reopened=lab.Session().accept(dict(self.job,op='replay',record=record))
        self.assertEqual(len(reopened['branches']),2)
        nodes[1]['parent']=1
        self.assertRaises(ValueError,lab.Session().accept,dict(self.job,op='replay',record=record))

    def test_stream(self):
        out=io.BytesIO()
        raw=''.join(json.dumps(job)+'\n' for job in (self.job,dict(self.req,stream=True)))
        lab.serve(io.BytesIO(raw.encode()),out)
        packets=[json.loads(row) for row in out.getvalue().splitlines()]
        self.assertGreater(len(packets),4)
        self.assertTrue(all(p.get('more') and p['seq']==2 and 'preview' in p['data'] for p in packets[1:-1]))
        self.assertNotIn('more',packets[-1])
        self.assertEqual(packets[-1]['data']['command']['base'],self.doc['original'])

if __name__=='__main__':
    unittest.main(verbosity=2)
