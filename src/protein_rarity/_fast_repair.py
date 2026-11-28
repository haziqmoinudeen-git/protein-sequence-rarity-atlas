# SPDX-License-Identifier: MIT
"""ctypes interface for the independently cross-checked C++ Re-Pair screen."""
import ctypes as ct
from hashlib import sha256
from pathlib import Path
from math import ceil, log2

FIELDS = ('operations','terminal_types','reusable_rules','reuse_events','direct_shared_rules','max_depth',
          'largest_reused','residues_under_maximal_reuse','median_rule_depth')


def fast_stats(sequence: str, library_path: str | Path) -> dict:
    """Return verified screen counts using an explicitly supplied shared library."""
    from .assembly import canonical
    seq = canonical(sequence)
    library = ct.CDLL(str(Path(library_path).resolve()))
    implementation = library.repair_screen
    implementation.argtypes = [ct.c_char_p,ct.c_int,ct.POINTER(ct.c_double)]
    implementation.restype = ct.c_int
    out = (ct.c_double*9)()
    data = seq.encode('ascii')
    status = implementation(data,len(seq),out)
    if status != 0:
        raise ValueError(f'Constructive grammar verification failed ({status}).')
    metrics = {key:int(value) if key!='median_rule_depth' else value for key,value in zip(FIELDS,out)}
    length = len(seq)
    ops = metrics['operations']
    lower = ceil(log2(length))
    if not lower<=ops<=length-1:
        raise RuntimeError('Compiled grammar cost is outside its valid bounds.')
    return {**metrics, 'doubling_lower_bound':lower,'sequential_cost':length-1,
            'reconstruction_sha256':sha256(data).hexdigest()}
