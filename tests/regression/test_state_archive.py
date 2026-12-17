"""Production-schema storage contract and optional C++ cross-language checks."""
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from decimal import Decimal, localcontext
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'scripts'))
import state_archive as archive
import h5py
import numpy as np


class StateArchiveTest(unittest.TestCase):
    def test_native_bjt_seed_converts_density_units_and_binds_mesh(self):
        import run_genius_bjt_mesh_sensitivity as bjt
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder);(root/'fields').mkdir()
            mesh=dict(nodes=[dict(id=0,x=0.,y=0.),dict(id=1,x=1.,y=0.)],
                      triangles=[],regions=[],contacts=[])
            meshpath=root/'mesh.json';meshpath.write_text(json.dumps(mesh))
            for name,value in [('ElectrostaticPotential',.1),('eQuasiFermiPotential',.2),
                               ('hQuasiFermiPotential',.3),('eDensity',1e18),('hDensity',1e8)]:
                (root/'fields'/f'{name}_region0.csv').write_text(
                    f'node_id,component0\n0,{value}\n1,{value}\n')
            output=root/'seed.h5'
            self.assertEqual(bjt.make_seed_state(root,output,meshpath),2)
            fields,meta=archive.read(output,2,archive.mesh_identity(mesh,1e-6))
            self.assertEqual(float(fields['electrons_m3'][0]),1e24)
            self.assertEqual(float(fields['holes_m3'][0]),1e14)
            self.assertEqual(len(meta['source_fields_sha256']),5)
            with self.assertRaises(ValueError):archive.read(output,2,archive.mesh_identity(mesh,1.))

    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.path = Path(self.temp.name)/'state.h5'
        self.fields = dict(psi=[0., .125, -.25], phin=[28.,28.,28.], phip=[0.,-0.,1e-200],
            electrons_m3=[1e26,1e12,0.], holes_m3=[1e-120,1e23,1e-30],
            electron_qf_increment_V=[1e-18,-1e-18,0.], electron_qf_reference_V=[28.,28.,28.],
            hole_qf_increment_V=[0.,-0.,1e-200], hole_qf_reference_V=[0.,0.,0.])
        self.meta = dict(mode='dd', mesh_sha256='a'*64, potential_origin_V=28., bias_V=40.)

    def assertFields(self, got):
        self.assertEqual(set(got), set(self.fields))
        for name in self.fields:
            self.assertEqual(np.asarray(got[name],dtype='<f8').tobytes(),
                             np.asarray(self.fields[name],dtype='<f8').tobytes(), name)

    def population_state(self):
        self.fields = {k: v for k, v in self.fields.items() if k not in archive.SPLIT}
        raw = [float.fromhex('0x1.0000000000001p+0'), np.nextafter(0., 1.), 0.]
        self.meta.update(state_variables='potential_density',
            population_coordinate_schema='vela.population-coordinates.v1',
            population_concentration_m3_per_internal=1e6)
        for key, physical in zip(archive.POPULATION, ('electrons_m3', 'holes_m3')):
            self.fields[key] = list(raw)
            self.fields[physical] = [float(v)*1e6 for v in raw]

    def test_population_coordinates_preserve_bits_and_translate(self):
        self.population_state()
        archive.write(self.path, self.fields, self.meta)
        self.assertFields(archive.read(self.path, 3, 'a'*64)[0])
        target=self.path.parent/'shifted.h5'
        archive.translate(self.path, target, 1., {0,1,2}, 3, 'a'*64)
        fields, _=archive.read(target, 3, 'a'*64)
        for key in archive.POPULATION:
            self.assertEqual(np.asarray(fields[key]).tobytes(), np.asarray(self.fields[key]).tobytes())

    def test_compensated_dg_electrostatic_tail_survives_reload_and_rebase(self):
        self.population_state()
        self.fields.update(electron_quantum_potential_V=[.25, .5, .25],
                           electron_quantum_potential_like_V=[-1., -2., -3.],
                           dg_electrostatic_potential_low_V=[0., 1e-18, 0.])
        archive.write(self.path, self.fields, self.meta)
        self.assertFields(archive.read(self.path, 3, 'a'*64)[0])
        moved = self.path.parent/'dg_rebase.h5'
        archive.translate(self.path, moved, .125, {0, 1, 2}, 3, 'a'*64)
        fields, _ = archive.read(moved, 3, 'a'*64)
        self.assertEqual(fields['psi'][1], 1e-18)
        self.assertEqual(fields['dg_electrostatic_potential_low_V'][1], 0.)
        np.testing.assert_array_equal(fields['electron_quantum_potential_V'], [.25, .5, .25])
        np.testing.assert_array_equal(fields['electron_quantum_potential_like_V'],
                                      [-.875, -1.875, -2.875])
        invalid = dict(self.fields)
        del invalid['electron_quantum_potential_like_V']
        with self.assertRaisesRegex(ValueError, 'Incomplete compensated DG'):
            archive.validate(invalid, self.meta)

    def test_population_potential_bits_reference_and_cpp_interop(self):
        self.population_state()
        self.fields['population_psi_normalized']=[21.200072448909626, -17.200072448909626, 0.]
        scale=.025851999786435535
        self.fields['psi']=[x*scale for x in self.fields['population_psi_normalized']]
        self.meta.update(population_potential_schema='vela.population-potential.v1',
            population_potential_scale_V=scale, population_potential_origin_V=self.meta['potential_origin_V'],
            population_potential_unit='V')
        archive.write(self.path,self.fields,self.meta)
        self.assertFields(archive.read(self.path,3,'a'*64)[0])
        tool=os.environ.get('VELA_STATE_ARCHIVE_TOOL')
        if tool:
            got=json.loads(subprocess.check_output([tool,'decode',str(self.path),'3','a'*64],text=True))
            self.assertFields(got['fields'])
            source=self.path.with_suffix('.json');source.write_text(json.dumps(dict(fields=self.fields,metadata=self.meta)))
            subprocess.run([tool,'encode',str(source),str(self.path)],check=True)
            self.assertFields(archive.read(self.path,3,'a'*64)[0])
        shifted=self.path.parent/'shifted.h5'
        archive.translate(self.path,shifted,1.,{0,1,2},3,'a'*64)
        moved, meta=archive.read(shifted,3,'a'*64)
        self.assertEqual(meta['potential_origin_V'],self.meta['potential_origin_V']+1.)
        self.assertEqual(meta['population_potential_origin_V'],meta['potential_origin_V'])
        with localcontext() as ctx:
            ctx.prec=100
            v0=Decimal.from_float(scale)
            expected=[float((Decimal.from_float(x)*v0-Decimal(1))/v0) for x in self.fields['population_psi_normalized']]
        self.assertEqual(np.asarray(moved['population_psi_normalized']).tobytes(),np.asarray(expected).tobytes())
        self.assertEqual(np.asarray(moved['psi']).tobytes(),np.asarray([x*scale for x in expected]).tobytes())
        for key in archive.POPULATION:
            self.assertEqual(np.asarray(moved[key]).tobytes(),np.asarray(self.fields[key]).tobytes())
        if tool:
            got=json.loads(subprocess.check_output([tool,'decode',str(shifted),'3','a'*64],text=True))
            self.assertEqual(got['metadata']['population_potential_origin_V'],meta['potential_origin_V'])
        for key in ('population_potential_schema','population_potential_scale_V','population_potential_origin_V','population_potential_unit'):
            meta=dict(self.meta);meta.pop(key)
            with self.assertRaises(ValueError):archive.validate(self.fields,meta)
        for update in (dict(population_potential_scale_V=0.),dict(population_potential_scale_V=True),
                       dict(population_potential_unit='mV'),dict(potential_origin_V=29.)):
            with self.assertRaises(ValueError):archive.validate(self.fields,dict(self.meta,**update))

    def test_normalized_tails_round_trip_and_frame_guard(self):
        self.population_state()
        scale = .025851999786435535
        self.fields['population_psi_normalized'] = [21.200072448909626, -17., 0.]
        self.fields['psi'] = [x * scale for x in self.fields['population_psi_normalized']]
        self.fields[archive.NORMALIZED_LOW[0]] = [1e-16, -1e-30, 0.]
        for key in archive.NORMALIZED_LOW[1:]:
            self.fields[key] = [-1e-30, 0., 0.]
        self.meta.update(population_potential_schema='vela.population-potential.v1',
                         population_potential_scale_V=scale, population_potential_unit='V',
                         population_potential_origin_V=self.meta['potential_origin_V'],
                         normalized_population_low_schema='vela.normalized-population-low.v1',
                         authoritative_fields=['population_psi_normalized', *archive.POPULATION,
                                               *archive.NORMALIZED_LOW])
        archive.write(self.path, self.fields, self.meta)
        self.assertFields(archive.read(self.path, 3, 'a'*64)[0])
        tool = os.environ.get('VELA_STATE_ARCHIVE_TOOL')
        if tool:
            result = subprocess.check_output([tool, 'decode', str(self.path), '3', 'a'*64], text=True)
            self.assertFields(json.loads(result)['fields'])
        with self.assertRaisesRegex(ValueError, 'explicit frame'):
            archive.translate(self.path, self.path.with_name('moved.h5'), 1., {0, 1}, 3, 'a'*64)
        for key in archive.NORMALIZED_LOW:
            incomplete = dict(self.fields)
            del incomplete[key]
            with self.assertRaises(ValueError):
                archive.validate(incomplete, self.meta)
        with self.assertRaises(ValueError):
            archive.validate(self.fields, dict(self.meta, authoritative_fields=[]))
        self.fields[archive.NORMALIZED_LOW[1]][2] = 1e-30
        with self.assertRaises(ValueError):
            archive.validate(self.fields, self.meta)

    def test_compensated_population_restart_and_frame_translation(self):
        self.population_state()
        self.fields['psi'] = [1., -1., 0.5]
        for key, physical in zip(archive.POPULATION, ('electrons_m3', 'holes_m3')):
            self.fields[key] = [1., 2., 4.]
            self.fields[physical] = [1e6, 2e6, 4e6]
        for key in archive.POPULATION_LOW:
            self.fields[key] = [2.0**-65, -2.0**-65, 2.0**-66]
        archive.write(self.path,self.fields,self.meta)
        self.assertFields(archive.read(self.path,3,'a'*64)[0])
        tool = os.environ.get('VELA_STATE_ARCHIVE_TOOL')
        if tool:
            result = subprocess.check_output([tool,'decode',str(self.path),'3','a'*64],text=True)
            self.assertFields(json.loads(result)['fields'])
        shifted = self.path.with_name('shifted.h5')
        archive.translate(self.path,shifted,1.,{0,1,2},3,'a'*64)
        moved, _ = archive.read(shifted,3,'a'*64)
        self.assertEqual(moved['psi'][0], self.fields['population_psi_low_V'][0])
        self.assertEqual(moved['population_psi_low_V'][0], 0.)
        for key in archive.POPULATION_LOW[1:]:
            np.testing.assert_array_equal(moved[key], self.fields[key])
        self.fields.pop(archive.POPULATION_LOW[2])
        with self.assertRaises(ValueError):
            archive.validate(self.fields,self.meta)

    def test_population_coordinates_reject_inconsistent_or_mixed_state(self):
        import copy
        self.population_state()
        fields, meta=copy.deepcopy(self.fields),dict(self.meta)
        mutations = [
            lambda f,m: f.pop(archive.POPULATION[1]),
            lambda f,m: m.pop('population_coordinate_schema'),
            lambda f,m: m.update(population_concentration_m3_per_internal=-1.),
            lambda f,m: m.update(population_concentration_m3_per_internal=True),
            lambda f,m: m.update(state_variables='potential_quasi_fermi'),
            lambda f,m: f['electrons_m3'].__setitem__(0, 42.),
            lambda f,m: f[archive.POPULATION[0]].__setitem__(0, -1.),
            lambda f,m: f.update({k:[0.]*3 for k in archive.SPLIT}),
        ]
        for mutation in mutations:
            with self.subTest(mutation=mutation):
                f,m=copy.deepcopy(fields),dict(meta);mutation(f,m)
                with self.assertRaises(ValueError):archive.write(self.path,f,m)
        self.assertFalse(self.path.exists())

    @unittest.skipUnless(os.environ.get('VELA_STATE_ARCHIVE_TOOL'), 'C++ tool supplied by CTest')
    def test_population_cpp_python_interop(self):
        self.population_state()
        tool=os.environ['VELA_STATE_ARCHIVE_TOOL']
        archive.write(self.path,self.fields,self.meta)
        got=json.loads(subprocess.check_output([tool,'decode',str(self.path),'3','a'*64],text=True))
        self.assertFields(got['fields'])
        source=self.path.with_suffix('.json')
        source.write_text(json.dumps(dict(fields=self.fields,metadata=self.meta)))
        subprocess.run([tool,'encode',str(source),str(self.path)],check=True)
        self.assertFields(archive.read(self.path,3,'a'*64)[0])

    def test_roundtrip_thermal_and_split(self):
        self.meta['mode'] = 'electrothermal'
        self.fields['temperature_K'] = [300.,327.25,401.5]
        archive.write(self.path, self.fields, self.meta)
        got, metadata = archive.read(self.path, 3, 'a'*64)
        self.assertFields(got)
        self.assertEqual(metadata, self.meta)

    def test_three_block_packed_state_roundtrip_and_partial_rejection(self):
        self.meta.update(packed_potential_scale_V=.03125,
                         split_state_schema='vela.split-dd-state.v1',split_mesh_fingerprint='test-mesh')
        for block,name in enumerate(archive.PACKED):
            self.fields[name]=[8. if block==0 else 1e-18]*3
            self.fields[name+'_low']=[float.fromhex('0x0.0000000000001p-1022'),1e-30,-1e-30]
        with localcontext() as ctx:
            ctx.prec=100
            d=lambda v:Decimal.from_float(float(v))
            for i in range(3):
                for block,name in enumerate(archive.PACKED):
                    value=(d(self.fields[name][i])+d(self.fields[name+'_low'][i]))*d(.03125)
                    if block:
                        car='electron' if block==1 else 'hole'
                        self.fields[car+'_qf_increment_V'][i]=float(value)
                        value+=d(self.fields[car+'_qf_reference_V'][i])
                    self.fields[('psi','phin','phip')[block]][i]=float(value)
        archive.write(self.path,self.fields,self.meta)
        self.assertFields(archive.read(self.path,3,'a'*64)[0])
        before=self.path.read_bytes()
        with self.assertRaises(ValueError):archive.translate(self.path,self.path.parent/'shift.h5',1.,{0,1,2},3,'a'*64)
        self.meta.pop('split_mesh_fingerprint')
        with self.assertRaises(ValueError):archive.write(self.path,self.fields,self.meta)
        self.assertEqual(before,self.path.read_bytes())
        self.meta['split_mesh_fingerprint']='test-mesh'
        self.fields['packed_psi'][0]+=1.
        with self.assertRaises(ValueError):archive.write(self.path,self.fields,self.meta)

    def test_row_bridge_preserves_signed_zero_and_split_low_bits(self):
        rows=archive.fields_to_rows(self.fields)
        self.assertIsInstance(rows[0]['psi'],float)
        self.assertFields(archive.rows_to_fields(rows))

    def test_reject_wrong_mesh_even_same_node_count(self):
        archive.write(self.path, self.fields, self.meta)
        with self.assertRaises(ValueError): archive.read(self.path, 3, 'b'*64)
        with self.assertRaises(ValueError): archive.read(self.path, 4, 'a'*64)

    def test_failed_commit_preserves_old_checkpoint(self):
        archive.write(self.path, self.fields, self.meta)
        before = self.path.read_bytes()
        with patch.object(archive.os, 'replace', side_effect=OSError('injected commit failure')):
            with self.assertRaises(OSError): archive.write(self.path, self.fields, self.meta)
        self.assertEqual(before, self.path.read_bytes())
        self.assertEqual(list(self.path.parent.iterdir()), [self.path])

    def test_reject_invalid_fields(self):
        self.fields.pop('electron_qf_increment_V')
        with self.assertRaises(ValueError): archive.write(self.path, self.fields, self.meta)
        self.assertFalse(self.path.exists())

    def test_translation_preserves_increment_rounding_remainder(self):
        archive.write(self.path,self.fields,self.meta)
        target=self.path.parent/'translated.h5'
        archive.translate(self.path,target,1e-18,{0,1},3,'a'*64)
        fields,meta=archive.read(target,3,'a'*64)
        self.assertEqual(meta['potential_origin_V'],28.)
        self.assertEqual(meta['bias_V']+meta['potential_origin_V'],self.meta['bias_V']+self.meta['potential_origin_V'])
        self.assertEqual(fields['electron_qf_increment_V'][0],0.)
        self.assertEqual(fields['electron_qf_increment_V'][1],-2e-18)
        self.assertEqual(fields['phin'][2],0.)
        np.testing.assert_array_equal(fields['electrons_m3'],self.fields['electrons_m3'])

    def test_reject_corrupt_units_dtype_and_temperature(self):
        for mutation in ('unit', 'type', 'temperature'):
            archive.write(self.path, self.fields, self.meta)
            with h5py.File(self.path, 'r+') as f:
                if mutation == 'unit': f['fields/psi'].attrs['unit'] = 'mV'
                if mutation == 'type':
                    del f['fields/psi']
                    f['fields'].create_dataset('psi', data=np.zeros(3,dtype='<f4')).attrs['unit'] = 'V'
                if mutation == 'temperature':
                    m = dict(self.meta, mode='electrothermal')
                    f.attrs['metadata_json'] = json.dumps(m)
            with self.assertRaises(ValueError): archive.read(self.path, 3, 'a'*64)

    @unittest.skipUnless(os.environ.get('VELA_STATE_ARCHIVE_TOOL'), 'C++ tool supplied by CTest')
    def test_cpp_python_interop(self):
        tool = os.environ['VELA_STATE_ARCHIVE_TOOL']
        self.meta['mode'] = 'electrothermal'
        self.fields['temperature_K'] = [300.,327.25,401.5]
        archive.write(self.path, self.fields, self.meta)
        output = subprocess.check_output([tool,'decode',str(self.path),'3','a'*64], text=True)
        got = json.loads(output)
        self.assertFields(got['fields'])
        self.assertEqual(got['metadata'], self.meta)
        input_path = self.path.with_suffix('.json')
        input_path.write_text(json.dumps(dict(fields=self.fields, metadata=self.meta)))
        subprocess.run([tool,'encode',str(input_path),str(self.path)], check=True)
        self.assertFields(archive.read(self.path,3,'a'*64)[0])
        with h5py.File(self.path,'r+') as f: f['fields/psi'].attrs['unit'] = 'mV'
        result = subprocess.run([tool,'decode',str(self.path),'3','a'*64], capture_output=True)
        self.assertNotEqual(result.returncode, 0)


if __name__ == '__main__': unittest.main()
