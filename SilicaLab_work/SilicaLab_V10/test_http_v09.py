"""Real loopback HTTP integration tests; isolated ephemeral server."""
import unittest,threading,json,urllib.request,urllib.error
from http.server import HTTPServer
from lab import Handler
from assay import forward
class HttpTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.server=HTTPServer(('127.0.0.1',0),Handler)
        cls.thread=threading.Thread(target=cls.server.serve_forever,daemon=True);cls.thread.start()
        cls.url=f'http://127.0.0.1:{cls.server.server_port}'
    @classmethod
    def tearDownClass(cls):cls.server.shutdown();cls.server.server_close();cls.thread.join()
    def request(self,path,data=None):
        req=urllib.request.Request(self.url+path,data=None if data is None else json.dumps(data).encode(),headers={'Content-Type':'application/json'})
        with urllib.request.urlopen(req,timeout=15) as r:return r.read()
    def test_pages_and_version(self):
        self.assertIn(b'Measurement lab',self.request('/assay'))
        # V0.10: the silica-fate workflow is the opening page; former opening page moved to /advanced.
        self.assertIn(b'Define my starting water',self.request('/'))
        self.assertIn(b'Water behavior',self.request('/advanced'))
        self.assertEqual(json.loads(self.request('/api/version'))['version'],'0.10')
    def test_forward_and_fit_roundtrip(self):
        a=json.loads(self.request('/api/assay/forward',{}))
        text='assay_time_min,absorbance\n'+''.join(f"{r['assay_time_min']},{r['absorbance']}\n" for r in a['rows'])
        b=json.loads(self.request('/api/assay/fit',dict(csv=text)))
        self.assertAlmostEqual(b['traces'][0]['eventual_reactive_mg_L'],200,places=3)
    def test_invalid_mass_returns_400(self):
        with self.assertRaises(urllib.error.HTTPError) as e:self.request('/api/assay/forward',dict(total=1))
        self.assertEqual(e.exception.code,400)
    def test_benchmark(self):
        b=json.loads(self.request('/api/audit'));self.assertEqual(len(b['runs']),48)
