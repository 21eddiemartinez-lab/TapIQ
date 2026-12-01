import hashlib,json,unittest
from pathlib import Path
from speciation import FAMILIES,equilibrium
from legacy_speciation_v08 import equilibrium as legacy_equilibrium
P=Path(__file__).parent
class SourceTests(unittest.TestCase):
    def test_archived_checksums(self):
        directory=P/'sources/jiji_labbez_2025'
        for r in json.loads((directory/'verified_checksums.json').read_text()):
            self.assertEqual(hashlib.sha256((directory/r['file']).read_bytes()).hexdigest(),r['sha256'])
    def test_exact_constants(self):
        lines=(P/'sources/jiji_labbez_2025/oligomerization_constant.dat').read_text().splitlines()
        constants=[float(line.split()[1]) for line in lines if line.strip().startswith('log_k')]
        self.assertEqual(constants,[FAMILIES[k][1] for k in ('dimer','linear_trimer','cyclic_trimer','cyclic_tetramer')])
    def test_deprotonation_transcription(self):
        mapping={'monomer':'monomer','dimer':'dimer','trimer_linear':'linear_trimer','trimer_cyclic':'cyclic_trimer','tetramer_cyclic':'cyclic_tetramer'}
        for line in (P/'sources/jiji_labbez_2025/parameter_file.dat').read_text().splitlines():
            fields=line.split()
            if not fields or fields[0].startswith('#') or 'nan' in fields:continue
            minimum,maximum,p0,a,b,c,d=map(float,fields[-7:])
            self.assertEqual(FAMILIES[mapping[fields[0]]][2][int(fields[2])-1],(p0,a,b,c,d,minimum))
    def test_source_change_preserves_mass(self):
        a=equilibrium(350,7,.1);old=legacy_equilibrium(350,7,.1)
        self.assertAlmostEqual(sum(a['groups'].values()),350,places=6)
        self.assertNotEqual(a['monomer_mg_L'],old['monomer_mg_L'])
        self.assertLess(abs(a['monomer_mg_L']-old['monomer_mg_L']),2)
