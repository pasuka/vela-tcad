"""Vela state/2 HDF5 contract. No legacy file sniffing or format fallback."""
import json
import math
import os
from pathlib import Path
import re
import tempfile
import hashlib
import struct
from decimal import Decimal, localcontext

import h5py
import numpy as np

SCHEMA = 'vela.state/2'
MAX_BYTES = 2**30
UNITS = {name:'V' for name in ('psi', 'phin', 'phip', 'electron_quantum_potential_V',
    'electron_quantum_potential_like_V', 'dg_electrostatic_potential_low_V',
    'electron_qf_increment_V', 'hole_qf_increment_V',
    'electron_qf_reference_V', 'hole_qf_reference_V')}
UNITS.update(electrons_m3='m^-3', holes_m3='m^-3', temperature_K='K')
REQUIRED = {'psi', 'phin', 'phip', 'electrons_m3', 'holes_m3'}
SPLIT = {'electron_qf_increment_V', 'hole_qf_increment_V',
         'electron_qf_reference_V', 'hole_qf_reference_V'}
PACKED = ('packed_psi', 'packed_electron_qf_increment', 'packed_hole_qf_increment')
PACKED_LOW = tuple(name+'_low' for name in PACKED)
UNITS.update({name:'1' for name in PACKED+PACKED_LOW})
UNITS['population_psi_normalized'] = '1'
UNITS['population_psi_low_normalized'] = '1'
POPULATION = ('population_electrons_internal', 'population_holes_internal')
POPULATION_LOW = ('population_psi_low_V', 'population_electrons_low_internal',
                  'population_holes_low_internal')
NORMALIZED_LOW = ('population_psi_low_normalized',) + POPULATION_LOW[1:]
UNITS[POPULATION_LOW[0]] = 'V'
UNITS.update({name:'internal_concentration' for name in POPULATION + POPULATION_LOW[1:]})


def mesh_identity(mesh, length_m_per_internal):
    """Canonical encoding shared with stateMeshIdentity, independent of JSON spacing."""
    if not math.isfinite(length_m_per_internal) or length_m_per_internal <= 0:
        raise ValueError('State mesh length unit must be positive and finite')
    data = bytearray(b'vela.mesh/1')
    def integer(v): data.extend(struct.pack('<Q', v))
    def real(v): data.extend(struct.pack('<d', v))
    def text(v):
        b = v.encode('utf-8'); integer(len(b)); data.extend(b)
    def indices(values):
        integer(len(values))
        for v in values: integer(v)
    real(length_m_per_internal)
    integer(len(mesh['nodes']))
    for n in mesh['nodes']: integer(n['id']); real(n['x']); real(n['y'])
    integer(len(mesh['triangles']))
    for c in mesh['triangles']: integer(c['id']); integer(c['region_id']); indices(c['node_ids'])
    integer(len(mesh['regions']))
    for r in mesh['regions']: integer(r['id']); text(r['name']); text(r['material']); indices(r['cell_ids'])
    integer(len(mesh['contacts']))
    for c in mesh['contacts']:
        integer(c['id']); text(c['name']); integer(c['region_id']); indices(c['node_ids'])
        edges = c.get('edge_node_ids', [])
        integer(len(edges))
        for a,b in edges: integer(a); integer(b)
    return hashlib.sha256(data).hexdigest()


def fields_to_rows(fields):
    # Keep binary64 values numeric. Formatting every element as decimal here
    # only makes the predictor parse it again; CSV export owns text formatting.
    names=list(fields)
    columns=[np.asarray(fields[name],dtype='<f8').tolist() for name in names]
    return [dict(zip(['node_id']+names,[str(i),*values])) for i,values in enumerate(zip(*columns))]


def inspect(path):
    """Read a self-described archive for reporting, without qualifying its mesh.

    Solver/seed callers must use read() with an independently known mesh identity.
    This entry is for table inspectors and conversion reports only.
    """
    path = Path(path)
    if path.suffix != '.h5' or path.stat().st_size > MAX_BYTES + 1024*1024:
        raise ValueError('Invalid state archive path/size')
    with h5py.File(path,'r') as f:
        metadata = json.loads(f.attrs['metadata_json'])
        count = int(f.attrs['node_count'])
    return read(path,count,metadata['mesh_sha256'])


def read_rows(path):
    return fields_to_rows(inspect(path)[0])


def rows_to_fields(rows):
    if not rows: raise ValueError('Empty state')
    names = set(rows[0])-{'node_id'}
    if not REQUIRED <= names or not names <= UNITS.keys(): raise ValueError('Unknown state columns')
    fields = {name:np.empty(len(rows),dtype='<f8') for name in names}
    seen = set()
    for row in rows:
        node = int(row['node_id'])
        if node in seen or node < 0 or node >= len(rows) or set(row)-{'node_id'} != names:
            raise ValueError('Invalid state node order or columns')
        seen.add(node)
        for name in names: fields[name][node] = float(row[name])
    return fields


def translate(source, destination, subtract, active_nodes, expected_nodes, expected_mesh_sha256):
    if not math.isfinite(subtract): raise ValueError('Invalid frame offset')
    if Path(destination).exists(): raise FileExistsError(destination)
    fields, metadata = read(source, expected_nodes, expected_mesh_sha256)
    if NORMALIZED_LOW[0] in fields:
        raise ValueError('Normalized population tails require an explicit frame transformation')
    if any(name in fields for name in PACKED):
        raise ValueError('Packed DD frame translation requires an explicit coordinate transformation')
    active = set(active_nodes)
    electrostatic_low = ('dg_electrostatic_potential_low_V'
                         if 'dg_electrostatic_potential_low_V' in fields else POPULATION_LOW[0])
    for i in range(expected_nodes):
        live = i in active
        for carrier in ('electron','hole'):
            ref,inc = carrier+'_qf_reference_V',carrier+'_qf_increment_V'
            if ref in fields:
                a,b=float(fields[ref][i]),float(fields[inc][i]);new=a-subtract
                fields[ref][i]=new if live else 0.
                fields[inc][i]=math.fsum((a,-subtract,-new,b)) if live else 0.
        for key in ('psi','phin','phip'):
            if key == 'psi' and electrostatic_low in fields:
                high, low = float(fields[key][i]), float(fields[electrostatic_low][i])
                translated = math.fsum((high, low, -subtract))
                fields[key][i] = translated
                fields[electrostatic_low][i] = math.fsum((high, low, -subtract, -translated))
            else:
                fields[key][i]=float(fields[key][i])-subtract if key=='psi' or live else 0.
    if 'population_psi_normalized' in fields:
        # Explicit frame conversion starts from authoritative normalized psi,
        # not its rounded physical output. A changed frame incurs one final
        # binary64 rounding; matching-frame read/write still preserves bits.
        scale = metadata['population_potential_scale_V']
        with localcontext() as ctx:
            ctx.prec = 100
            v0, offset = Decimal.from_float(float(scale)), Decimal.from_float(float(subtract))
            for i, raw in enumerate(fields['population_psi_normalized']):
                normalized = float((Decimal.from_float(float(raw))*v0-offset)/v0)
                fields['population_psi_normalized'][i] = normalized
                fields['psi'][i] = normalized * scale
    if 'dg_electrostatic_potential_low_V' in fields:
        fields['electron_quantum_potential_like_V'] += subtract
    metadata['potential_origin_V'] += subtract
    if 'population_psi_normalized' in fields:
        metadata['population_potential_origin_V'] = metadata['potential_origin_V']
    # Saved DD bias values are expressed in the solver reference frame.
    # Physical terminal bias = stored bias + potential_origin_V.
    if 'bias_V' in metadata: metadata['bias_V'] -= subtract
    if 'contact_biases_V' in metadata:
        metadata['contact_biases_V']={k:v-subtract for k,v in metadata['contact_biases_V'].items()}
    write(destination, fields, metadata)


def validate(fields, metadata):
    required = REQUIRED if metadata.get('mode') == 'dd' else {'psi', 'phin', 'phip', 'temperature_K'}
    if not required <= fields.keys() or not fields.keys() <= UNITS.keys():
        raise ValueError('Missing or unknown state field')
    if ('electrons_m3' in fields) != ('holes_m3' in fields):
        raise ValueError('Partial density pair')
    count = len(fields['psi'])
    if count < 1 or count * len(fields) * 8 > MAX_BYTES:
        raise ValueError('Invalid or oversized dimensions')
    if metadata.get('mode') not in ('dd', 'electrothermal'):
        raise ValueError('Unknown equation mode')
    if not re.fullmatch('[0-9a-f]{64}', metadata.get('mesh_sha256', '')):
        raise ValueError('Mesh identity required')
    if type(metadata['potential_origin_V']) not in (int, float) or not math.isfinite(metadata['potential_origin_V']):
        raise ValueError('Invalid potential origin')
    if len(json.dumps(metadata, allow_nan=False).encode()) > 65536:
        raise ValueError('Metadata too large')
    if ('temperature_K' in fields) != (metadata['mode'] == 'electrothermal'):
        raise ValueError('Temperature/mode mismatch')
    if 'electron_quantum_potential_like_V' in fields and 'electron_quantum_potential_V' not in fields:
        raise ValueError('Partial quantum state')
    if 'dg_electrostatic_potential_low_V' in fields and (
            metadata['mode'] != 'dd' or metadata.get('state_variables') != 'potential_density'
            or 'electron_quantum_potential_like_V' not in fields):
        raise ValueError('Incomplete compensated DG state')
    if len(SPLIT.intersection(fields)) not in (0, 4):
        raise ValueError('Partial split QF state')
    packed = len(set(PACKED).intersection(fields))
    low = len(set(PACKED_LOW).intersection(fields))
    if (packed not in (0,3) or low not in (0,3) or (low and not packed)
            or bool(packed) != ('packed_potential_scale_V' in metadata)
            or bool(low) != ('split_state_schema' in metadata)
            or bool(low) != ('split_mesh_fingerprint' in metadata)):
        raise ValueError('Incomplete packed DD state')
    if packed:
        scale=metadata['packed_potential_scale_V']
        if (metadata['mode'] != 'dd' or not SPLIT <= fields.keys()
                or type(scale) not in (int,float) or not math.isfinite(scale) or scale<=0):
            raise ValueError('Invalid packed DD state scale or mode')
    if low and (metadata['split_state_schema'] != 'vela.split-dd-state.v1'
                or not isinstance(metadata['split_mesh_fingerprint'],str)
                or not metadata['split_mesh_fingerprint']):
        raise ValueError('Invalid split DD identity')
    for name, values in fields.items():
        a = np.asarray(values, dtype='<f8')
        if a.shape != (count,) or not np.all(np.isfinite(a)):
            raise ValueError('Invalid field '+name)
    population = [name in fields for name in POPULATION]
    if (population[0] != population[1]
            or population[0] != ('population_coordinate_schema' in metadata)
            or population[0] != ('population_concentration_m3_per_internal' in metadata)):
        raise ValueError('Incomplete population coordinates')
    if population[0]:
        factor = metadata['population_concentration_m3_per_internal']
        if (metadata['mode'] != 'dd' or metadata.get('state_variables') != 'potential_density'
                or packed or SPLIT.intersection(fields)
                or metadata['population_coordinate_schema'] != 'vela.population-coordinates.v1'
                or type(factor) not in (int, float) or not math.isfinite(factor) or factor <= 0):
            raise ValueError('Invalid population coordinate metadata')
        for raw, physical in zip(POPULATION, ('electrons_m3', 'holes_m3')):
            values = np.asarray(fields[raw], dtype='<f8')
            with np.errstate(over='ignore', under='ignore'):
                converted = values * factor
            if (np.any(values < 0) or not np.all(np.isfinite(converted))
                    or not np.array_equal(converted, np.asarray(fields[physical], dtype='<f8'))):
                raise ValueError('Population coordinates disagree with physical fields')
    potential = 'population_psi_normalized' in fields
    identity = ('population_potential_schema', 'population_potential_scale_V',
                'population_potential_origin_V', 'population_potential_unit')
    if any(potential != (key in metadata) for key in identity):
        raise ValueError('Incomplete population potential coordinates')
    if potential:
        scale = metadata['population_potential_scale_V']
        origin = metadata['population_potential_origin_V']
        if (not population[0] or metadata['population_potential_schema'] != 'vela.population-potential.v1'
                or metadata['population_potential_unit'] != 'V' or type(scale) not in (int,float)
                or not math.isfinite(scale) or scale <= 0 or type(origin) not in (int,float)
                or not math.isfinite(origin) or origin != metadata['potential_origin_V']):
            raise ValueError('Invalid population potential identity')
        with np.errstate(over='ignore', under='ignore'):
            physical = np.asarray(fields['population_psi_normalized'], dtype='<f8') * scale
        if not np.all(np.isfinite(physical)) or not np.array_equal(physical, np.asarray(fields['psi'], dtype='<f8')):
            raise ValueError('Population potential disagrees with physical field')
    normalized_low = NORMALIZED_LOW[0] in fields
    if normalized_low != ('normalized_population_low_schema' in metadata):
        raise ValueError('Missing or stale normalized population tail schema')
    if normalized_low:
        highs = ('population_psi_normalized',) + POPULATION
        if (not potential or POPULATION_LOW[0] in fields or not set(NORMALIZED_LOW) <= fields.keys()
                or metadata['normalized_population_low_schema'] != 'vela.normalized-population-low.v1'
                or metadata.get('authoritative_fields') != list(highs + NORMALIZED_LOW)):
            raise ValueError('Invalid normalized population tail metadata')
        for primary, correction in zip(highs, NORMALIZED_LOW):
            high = np.asarray(fields[primary], dtype='<f8')
            tail = np.asarray(fields[correction], dtype='<f8')
            if np.any(high + tail != high):
                raise ValueError('Invalid normalized population coordinate pair')
        if np.any((np.asarray(fields[POPULATION[0]]) == 0) != (np.asarray(fields[POPULATION[1]]) == 0)):
            raise ValueError('Inconsistent inactive population')
    elif any(name in fields for name in POPULATION_LOW):
        if not all(name in fields for name in POPULATION_LOW) or not population[0] or potential:
            raise ValueError('Incomplete compensated population coordinates')
        for block, (primary, correction) in enumerate(zip(('psi',) + POPULATION, POPULATION_LOW)):
            high = np.asarray(fields[primary])
            tail = np.asarray(fields[correction])
            if np.any(high + tail != high) or (block and np.any(high <= 0)):
                raise ValueError('Invalid compensated population coordinate pair')
    if SPLIT <= fields.keys():
        for carrier, qf in (('electron', 'phin'), ('hole', 'phip')):
            combined = np.asarray(fields[carrier+'_qf_reference_V']) + np.asarray(fields[carrier+'_qf_increment_V'])
            value = np.asarray(fields[qf])
            ceiling = 32*np.finfo(float).eps*np.maximum(1., np.maximum(abs(value), abs(combined)))
            if not np.all(np.isfinite(combined)) or np.any(abs(value-combined) > ceiling):
                raise ValueError('Inconsistent split QF state')
    if packed:
        with localcontext() as context:
            context.prec=100
            d=lambda value:Decimal.from_float(float(value))
            for i in range(count):
                for block,name in enumerate(PACKED):
                    increment=(d(fields[name][i])+(d(fields[name+'_low'][i]) if low else Decimal(0)))*d(scale)
                    expected=increment
                    if block:
                        car='electron' if block==1 else 'hole'
                        if float(increment)!=float(fields[car+'_qf_increment_V'][i]):
                            raise ValueError('Inconsistent packed QF increment')
                        expected+=d(fields[car+'_qf_reference_V'][i])
                    value=float(fields[('psi','phin','phip')[block]][i])
                    # Packed-without-tail uses the original rounded reference + increment.
                    rounded=float(expected) if low or not block else float(fields[car+'_qf_reference_V'][i])+float(increment)
                    if (low or not block) and value!=rounded:
                        raise ValueError('Inconsistent packed physical field')
    return count


def write(path, fields, metadata):
    path = Path(path)
    if path.suffix != '.h5':
        raise ValueError('State path must end in .h5')
    count = validate(fields, metadata)
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, temporary = tempfile.mkstemp(prefix=path.name+'.tmp.', dir=path.parent)
    os.close(fd)
    try:
        with h5py.File(temporary, 'w') as f:
            f.attrs['schema'] = SCHEMA
            f.attrs['node_count'] = np.uint64(count)
            f.attrs['metadata_json'] = json.dumps(metadata, allow_nan=False, separators=(',', ':'))
            group = f.create_group('fields')
            for name in sorted(fields):
                d = group.create_dataset(name, data=np.asarray(fields[name], dtype='<f8'))
                d.attrs['unit'] = UNITS[name]
            f.flush()
        os.replace(temporary, path)
    finally:
        if os.path.exists(temporary):
            os.unlink(temporary)


def read(path, expected_nodes, expected_mesh_sha256):
    path = Path(path)
    if path.suffix != '.h5' or path.stat().st_size > MAX_BYTES+2**20:
        raise ValueError('Invalid path or oversized state')
    if not re.fullmatch('[0-9a-f]{64}', expected_mesh_sha256):
        raise ValueError('Expected mesh identity required')
    def text(value):
        if isinstance(value, bytes): return value.decode('utf-8')
        if not isinstance(value, str): raise ValueError('Expected scalar string attribute')
        return value
    with h5py.File(path, 'r') as f:
        if text(f.attrs['schema']) != SCHEMA:
            raise ValueError('Unsupported schema')
        raw_count = np.asarray(f.attrs['node_count'])
        if raw_count.shape != () or raw_count.dtype.kind != 'u' or raw_count.dtype.itemsize != 8:
            raise ValueError('Node count must be scalar uint64')
        count = int(raw_count)
        if count != expected_nodes or count < 1:
            raise ValueError('Node count mismatch')
        raw = text(f.attrs['metadata_json'])
        if len(raw.encode()) > 65536: raise ValueError('Metadata too large')
        metadata = json.loads(raw)
        if metadata['mesh_sha256'] != expected_mesh_sha256:
            raise ValueError('Mesh identity mismatch')
        group = f['fields']
        if not 4 <= len(group) <= len(UNITS) or count*len(group)*8 > MAX_BYTES:
            raise ValueError('Invalid or oversized dimensions')
        fields = {}
        for name in group:
            if name not in UNITS: raise ValueError('Unknown field')
            d = group[name]
            if d.shape != (count,) or d.dtype != np.dtype('<f8') or text(d.attrs['unit']) != UNITS[name]:
                raise ValueError('Field type, dimensions or units mismatch')
            fields[name] = d[...]
    validate(fields, metadata)
    return fields, metadata
