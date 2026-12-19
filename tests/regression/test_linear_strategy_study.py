"""Exercise the independent strategy experiment on a known nonsymmetric system."""
import hashlib
import json
import sys
import os
from pathlib import Path
import struct
import subprocess
import tempfile
import unittest

ROOT=Path(__file__).resolve().parents[2]
MODES=['eigen_colamd','eigen_amd','default','unsym','noscale','pivot1',
       'given_colamd','given_amd','given_colamd_noscale','given_colamd_unsym','given_colamd_pivot1']


def capture(path,scale,solver_input=False):
    n=6
    columns=[[(j,scale*(5+j)),((j+1)%n,.3),((j+3)%n,-.2)] for j in range(n)]
    columns=[sorted(c) for c in columns]
    outer=[3*j for j in range(n+1)]
    inner=[i for c in columns for i,v in c];values=[v for c in columns for i,v in c]
    exact=[1.,-2.,3.,-4.,5.,-6.];rhs=[0.]*n
    for j,c in enumerate(columns):
        for i,v in c:rhs[i]+=v*exact[j]
    matrix=struct.pack('<QQQ',n,n,len(values))+struct.pack('<7i',*outer)+struct.pack('<18i',*inner)+struct.pack('<18d',*values)
    vector=lambda x:struct.pack('<Q',n)+struct.pack('<6d',*x)
    if solver_input:
        path.write_bytes(b'VELALU02'+struct.pack('<QQ',0,0)+matrix+vector(rhs)+vector(exact))
    else:
        path.write_bytes(b'VELALU01'+struct.pack('<QQ',0,0)+matrix+vector(rhs)+matrix+vector(rhs)+vector([1.]*n)*3+vector(exact))


class StrategyStudyTests(unittest.TestCase):
    def replay_tool(self):
        name = 'linear_solver_replay' + ('.exe' if os.name == 'nt' else '')
        tool = Path(os.environ.get('VELA_LINEAR_REPLAY_EXE', ROOT/'build-release'/name))
        if not tool.is_file():
            self.skipTest('Build linear_solver_replay')
        return tool

    def test_sample_replay_without_block_layout(self):
        tool = self.replay_tool()
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            info = dict(backend="sparselu", rows=2, nnz=4, mantissa_bits=53,
                        coordinates="linear_solver_input", precision_mode="native",
                        backend_mantissa_bits=53)
            header = "%%MatrixMarket matrix coordinate real general\n2 2 4\n"
            entries = "1 1 3\n2 1 2\n1 2 1\n2 2 4\n"
            vectors = "rhs,direction\n1,1\n-6,-2\n"

            def run(meta=info, matrix=entries, data=vectors, backend="sparselu"):
                (root/'sample.json').write_text(json.dumps(meta))
                (root/'matrix.mtx').write_text(header + matrix)
                (root/'vectors.csv').write_text(data)
                return subprocess.run([str(tool), backend, str(root/'report.json'),
                                       '--sample', str(root)], capture_output=True, text=True)

            result = run()
            self.assertEqual(result.returncode, 0, result.stderr)
            report = root/'report.json'
            row = json.loads(report.read_text())["systems"][0]
            self.assertEqual(row["coordinate_scope"], "solver_input_only")
            for name in ("normwise_backward_error", "componentwise_backward_error",
                         "direction_difference_inf", "repeated_rhs_error_inf"):
                self.assertLess(float(row[name]), 1e-14)
            report.unlink()
            sample = root/'sample-000'
            sample.mkdir()
            for name in ('sample.json', 'matrix.mtx', 'vectors.csv'):
                (root/name).replace(sample/name)
            row = dict(info, directory=sample.name, key="sample", case="coupled",
                       matrix=hashlib.sha256((sample/'matrix.mtx').read_bytes()).hexdigest(),
                       vectors=hashlib.sha256((sample/'vectors.csv').read_bytes()).hexdigest())
            (root/'summary.json').write_text(json.dumps([row]))
            cmd = [sys.executable, str(ROOT/'scripts/replay_sdevice_matrices.py'), str(root), str(tool)]
            run_batch = subprocess.run([*cmd, str(root/'results'), '--backend', 'sparseqr'],
                                       text=True, capture_output=True)
            self.assertEqual(run_batch.returncode, 0, run_batch.stdout + run_batch.stderr)
            audit = json.loads((root/'results'/'summary.json').read_text())
            self.assertEqual([r['backend'] for r in audit], ['sparselu', 'sparseqr'])
            self.assertEqual([r['same'] for r in audit], [True, False])
            (sample/'vectors.csv').write_text(vectors + "1,0\n")
            failed = subprocess.run([*cmd, str(root/'invalid')], text=True, capture_output=True)
            self.assertNotEqual(failed.returncode, 0)
            self.assertIn("changed matrix or vectors", failed.stderr)
            for args in [dict(meta=dict(info, mantissa_bits=64)),
                         dict(meta=dict(info, precision_mode="promoted")),
                         dict(matrix=entries.replace("2 1", "1 1", 1)),
                         dict(matrix=entries.replace("1 2 1", "1 2 0").replace("2 2 4", "2 2 0")),
                         dict(matrix=entries[:-3]), dict(data=vectors+"1,0\n"),
                         dict(backend="sparselu_eliminated_keep_psi")]:
                with self.subTest(**args):
                    rejected = run(**args)
                    self.assertNotEqual(rejected.returncode, 0)
                    if "2 2 0" in args.get("matrix", ""):
                        self.assertIn("Empty matrix column", rejected.stderr)
                    self.assertFalse(report.exists())

    def test_solver_input_capture_has_no_unscaled_claim(self):
        tool = self.replay_tool()
        env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
        env.pop('VELA_LINEAR_CAPTURE_DIR',None)
        if os.name=='nt':env['PATH']='D:/msys64/ucrt64/bin;'+env.get('PATH','')
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);source=root/'input.bin';out=root/'result.json';capture(source,1.,solver_input=True)
            subprocess.run([str(tool),'sparselu',str(out),str(source)],env=env,check=True,capture_output=True)
            quality=json.loads(out.read_text())['systems'][0]['quality']
            self.assertFalse(quality['raw_available']);self.assertNotIn('raw',quality)
            self.assertEqual(quality['coordinate_scope'],'solver_input_only')
            self.assertLess(max(quality['relative_solver_step_difference_by_block']),1e-12)

    def test_all_strategies_solve_known_system_and_changed_values(self):
        name='linear_solver_strategy_study'+('.exe' if os.name=='nt' else '')
        tool=Path(os.environ.get('VELA_STRATEGY_STUDY_EXE',ROOT/'build-release'/name))
        if not tool.is_file():self.skipTest('Build the optional Release strategy diagnostic or set VELA_STRATEGY_STUDY_EXE')
        env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
        if os.name=='nt':env['PATH']='D:/msys64/ucrt64/bin;'+env.get('PATH','')
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);files=[root/'a.bin',root/'b.bin']
            for p,s in zip(files,[1.,2.]):capture(p,s)
            for mode in MODES:
                with self.subTest(mode=mode):
                    out=root/(mode+'.json')
                    subprocess.run([str(tool),mode,str(out),*map(str,files)],env=env,check=True,capture_output=True)
                    result=json.loads(out.read_text());self.assertEqual(result['status'],'pass')
                    self.assertEqual(len(result['systems']),2)
                    for row in result['systems']:
                        self.assertLess(max(row['quality']['relative_raw_step_difference_by_block']),1e-12)
                        if mode.startswith('given_') and not mode.endswith('unsym'):
                            self.assertTrue(row['matches_input_q'])


if __name__=='__main__':unittest.main()
