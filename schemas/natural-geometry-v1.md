# Natural geometry in an AIM result

Natural atoms, interatomic surfaces, connecting paths, and critical
events share the [result envelope](aim-result-v1.schema.json).
The JSON manifest records how to interpret the arrays. Optional HDF5
storage keeps those arrays in a sibling file with their shapes, units,
and checksums. Keep the files together. The same geometry can also be
stored as inline JSON.

Set **metadata.natural_geometry.schema** to **aim.natural_geometry.v1**
and put an ordered list in **metadata.natural_geometry.objects**. Each
object has an **id**, a **kind** (natural_atom, natural_ias, path,
or event), its **space_dimension** \(d\), and a list of **patches**.
Keep the state and physical or joint coordinate frame in **selection**.
Object metadata can record adjacent basin IDs, critical-point types,
the source field, and continuation or orientation conventions.

A patch has an **id**, **parameter_units**, an **arrays** mapping from the
roles below to result array names, and an optional **fields** mapping.
Use one sample ordering throughout a patch.

| Role | Shape | Contents |
| --- | --- | --- |
| time | [nt] | Shared time of each slice, in strictly increasing order |
| positions | [nt, ns, d] | Spatial positions in the selected frame |
| parameters | [ns, k] | Chart coordinate of each sample, with \(k=d\) for the atom, \(k=d-1\) for the IAS, \(k=1\) for a path, and \(k=0\) for an event |
| jacobian | [nt, ns] | Physical measure per chart measure |
| normal | [nt, ns, d] | Oriented IAS normal |
| frame | [nt, ns, d, d] | Local frame with the row or column convention recorded in patch metadata |
| weights | [ns] or [nt, ns] | Chart quadrature weights, with their relation to the Jacobian stated in metadata |
| cells | [nc, arity] | Zero-based sample indices for ordered edges, faces, or higher-dimensional cells |
| anchor | [nt, d] | Attractor or saddle used by the chart |
| launch_frame | [nt, d, d] | Ordered launch directions at the anchor |
| fields | prefix [nt, ns] | Per-sample observables with optional component axes, such as density, current, traction, or a Hessian |

The first four roles are required. A single time entry represents a
static chart. A moving three-particle joint chart uses \(d=9\).
A physical-space plot of it is a separate object with projection
information in metadata. Start a new patch where the topology, sample
mesh, or chart changes.

Call the validating adapter from AIM's tools directory or add that
directory to Python's module search path.

~~~python
from aim_natural_geometry_io import read_natural_geometry, write_natural_geometry

write_natural_geometry(document, "chart.json", hdf5_name="chart.h5")
restored = read_natural_geometry("chart.json")
~~~

The restored document has inline arrays with the original data and
metadata. The loader checks the HDF5 digests before reading the arrays
and verifies their time axes, roles, shapes, and cell indices. Evaluating
new points on the chart requires the underlying wavefunction or field
provider named by its provenance and selection.
