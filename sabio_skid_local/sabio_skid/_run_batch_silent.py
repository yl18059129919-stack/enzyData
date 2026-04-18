import os
import sys
import runpy
from contextlib import redirect_stdout, redirect_stderr

os.environ['SKID_ROW_LIMIT'] = '500'
os.environ['SKID_NO_CANDIDATE_LIMIT'] = '500'
runner_out = r"C:\Users\YangLu\Desktop\data scraping\_runner_batch500_stdout.log"
runner_err = r"C:\Users\YangLu\Desktop\data scraping\_runner_batch500_stderr.log"
script = r"C:\Users\YangLu\Desktop\data scraping\build_skid_literature_completion.py"
sys.argv = [script, '--batch_size', '500']
with open(runner_out, 'w', encoding='utf-8') as f_out, open(runner_err, 'w', encoding='utf-8') as f_err:
    with redirect_stdout(f_out), redirect_stderr(f_err):
        runpy.run_path(script, run_name='__main__')
