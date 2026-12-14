"""Load the Shenzhen .npy/.npz files (object arrays, pickled) with a restricted unpickler: only numpy array/dtype/scalar
reconstruction and plain Python containers are allowed, so a planted pickle cannot run code."""
import io, pickle, zipfile, numpy as np
from numpy.lib import format as npf

ALLOWED = {("numpy.core.multiarray", "_reconstruct"), ("numpy._core.multiarray", "_reconstruct"),
           ("numpy", "ndarray"), ("numpy", "dtype"), ("numpy.core.multiarray", "scalar"), ("numpy._core.multiarray", "scalar"),
           ("builtins", "dict"), ("builtins", "list"), ("builtins", "tuple"), ("builtins", "set"), ("builtins", "int"),
           ("builtins", "float"), ("builtins", "str"), ("builtins", "bool"), ("collections", "OrderedDict"),
           ("numpy.dtypes", "Float64DType"), ("numpy.dtypes", "Int64DType"), ("numpy.dtypes", "Int32DType"), ("numpy.dtypes", "BoolDType"),
           ("numpy.dtypes", "ObjectDType"), ("numpy.dtypes", "UInt8DType"), ("numpy.dtypes", "Int8DType"), ("numpy.dtypes", "Float32DType")}


class R(pickle.Unpickler):
    def find_class(self, module, name):
        if (module, name) in ALLOWED:
            return super().find_class(module, name)
        raise pickle.UnpicklingError(f"blocked global {module}.{name}")


def _npy(f):
    version = npf.read_magic(f)
    shape, fortran, dtype = (npf.read_array_header_1_0(f) if version == (1, 0) else npf.read_array_header_2_0(f))
    if dtype.hasobject:
        return R(f, encoding="latin1").load()
    return np.fromfile(f, dtype=dtype).reshape(shape) if hasattr(f, "fileno") else np.frombuffer(f.read(), dtype=dtype).reshape(shape)


def load_npy(path):
    with open(path, "rb") as f:
        return _npy(io.BytesIO(f.read()))


def load_npz(path):
    out = {}
    with zipfile.ZipFile(path) as z:
        for n in z.namelist():
            out[n[:-4] if n.endswith(".npy") else n] = _npy(io.BytesIO(z.read(n)))
    return out
