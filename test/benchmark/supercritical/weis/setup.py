# 1-D problems of Weis et al. (2014)
from __future__ import print_function
from t2data import *
from t2incons import *
import json
json.encoder.FLOAT_REPR = lambda o: format(o, '0.12g')
import os

AUTOUGH2 = 'AUTOUGH2_2S'
model_dir = './run'
orig_dir = os.getcwd()
if not os.path.isdir(model_dir): os.makedirs(model_dir)
os.chdir(model_dir)

model_name = 'weis'

dx, nx = 10, 200
dy, dz = 10, 10
geo = mulgrid().rectangular([dx] * nx, [dy], [dz], atmos_type = 2)
geo.write('g' + model_name + '.dat')

dat = t2data()
dat.title = 'Weis test problem'

dat.grid = t2grid().fromgeo(geo)

rock = dat.grid.rocktypelist[0]
rock.density = 2700.
rock.porosity = 0.1
rock.permeability = np.ones(3) * 1e-15
rock.conductivity = 3.
rock.specific_heat = 880.

dat.relative_permeability = {'type': 1, 'parameters': [0.3, 0.0, 1.0, 0.7, 0.]}
dat.capillarity = {'type': 1, 'parameters': [0., 0., 1., 0., 0.]}
dat.start = True

yr = 365.25 * 24 * 60 * 60

dat.parameter.update(
    {
     'print_interval': 1,
     'gravity': 9.8,
     'default_incons': [1e5, 20.],
     'const_timestep': 1 * yr,
     'max_timestep': 1 * yr,
     'max_timesteps': 4000,
     'relative_error': 1.e-5,
     'absolute_error': 1.,
     'derivative_increment': 1.e-8
     })

dat.parameter['option'][1] = 1
dat.parameter['option'][11] = 2 # permeability weighting
dat.parameter['option'][16] = 5 
dat.parameter['option'][20] = 1 # VPL off
dat.parameter['option'][23] = 0 # MULKOM compatibility off
dat.parameter['option'][24] = 2 # initial output

# Upstream BC block:
col = geo.columnlist[0]
lay = geo.layerlist[-1]
blkname = geo.block_name(lay.name, col.name)
blk = dat.grid.block[blkname]
vol = 0.
bc_name = 'bc  0'
bcblk = t2block(bc_name, vol, rock, np.array([0., 0.5 * dy, -0.5 * dz]))
dat.grid.add_block(bcblk)
area = dy * dz
con = t2connection([bcblk, blk], 1,
                   [geo.atmosphere_connection, 0.5 * dx],
                   area, 0.)
dat.grid.add_connection(con)

# Downstream BC block:
col = geo.columnlist[-1]
lay = geo.layerlist[-1]
blkname = geo.block_name(lay.name, col.name)
blk = dat.grid.block[blkname]
vol = 0.
bc_name = 'bc  1'
bcblk = t2block(bc_name, vol, rock, np.array([nx * dx, 0.5 * dy, -0.5 * dz]))
dat.grid.add_block(bcblk)
area = dy * dz
con = t2connection([blk, bcblk], 1,
                   [0.5 * dx, geo.atmosphere_connection],
                   area, 0.)
dat.grid.add_connection(con)

mesh_filename = 'g' + model_name + '.msh'
geo.write_mesh(mesh_filename, file_format = 'gmsh22')

cases = [
    {'name': '4a', 'horizontal': True, 'stop': 250,
     'Tup': 350, 'Tdown': 150, 'Pup': 50e6, 'Pdown': 25e6},
    {'name': '4b', 'horizontal': False, 'stop': 750,
     'Tup': 350, 'Tdown': 150, 'Pup': 50e6, 'Pdown': 25e6},
    {'name': '4c', 'horizontal': True, 'stop': 120,
     'Tup': 450, 'Tdown': 300, 'Pup': 40e6, 'Pdown': 20e6},
    {'name': '4d', 'horizontal': False, 'stop': 350,
     'Tup': 450, 'Tdown': 300, 'Pup': 40e6, 'Pdown': 20e6},
    {'name': '4e', 'horizontal': True, 'stop': 1500,
     'Tup': 500, 'Tdown': 350, 'Pup': 15e6, 'Pdown': 1e6},
    {'name': '4f', 'horizontal': False, 'stop': 1500,
     'Tup': 500, 'Tdown': 350, 'Pup': 15e6, 'Pdown': 1e6},
    {'name': '5a', 'horizontal': True, 'stop': 200,
     'Tup': 400, 'Tdown': 150, 'Pup': 20e6, 'Pdown': 1e6},
    {'name': '5c', 'horizontal': False, 'stop': 1000,
     'Tup': 400, 'Tdown': 150, 'Pup': 20e6, 'Pdown': 1e6}
]

for case in cases:

    dat.simulator = 'AUTOUGH2.2EWA'
    dat.multi = {'eos': 'EWA', 'num_components': 2, 'num_phases': 2,
             'num_equations': 3, 'num_secondary_parameters': 6}
    model_case_name = model_name + '_' + case['name']
    dat.title = 'Weis test problem ' + case['name']
    dat.parameter['tstop'] = case['stop'] * yr
    for con in dat.grid.connectionlist:
        con.dircos = 0. if case['horizontal'] else -1.
    dat.write(model_case_name + '.dat')

    vals = []
    Xa = 1e-10
    for col in geo.columnlist:
        x = col.centre[0]
        xi = x / (nx * dx)
        P = (1. - xi) * case['Pup'] + xi * case['Pdown']
        T = case['Tdown']
        vals.append([P, Xa, T])
    vals.append([case['Pup'], Xa, case['Tup']])
    vals.append([case['Pdown'], Xa, case['Tdown']])
    inc = dat.grid.incons(np.array(vals))
    inc.write(model_case_name + '.incon')

    dat.run(simulator = AUTOUGH2, silent = True)

    dat.simulator = 'AUTOUGH2.2EW'
    dat.multi = {'eos': 'EW', 'num_components': 1, 'num_phases': 2,
             'num_equations': 2, 'num_secondary_parameters': 6}
    inc = dat.grid.incons(np.array(vals)[:, ::2])
    jsondata = dat.json(geo, mesh_filename, incons = inc)
    jsondata['eos'] = {'name': 'se', 'conditions': 'pressure'}
    jsondata['thermodynamics'] = {'name': 'IAPWS'}
    jsondata['output']['fields'] = {'fluid': ['liquidlike_fraction']}
    jsondata['time']['step']['solver'] = {'linear': {'preconditioner': {'type': 'bjacobi'}}}
    jsondata['gravity'] = [0, 0, -dat.parameter['gravity']] if case['horizontal'] \
        else [-dat.parameter['gravity'], 0, 0]
    json.dump(jsondata, open(model_case_name + '.json', 'w'), indent = 2, sort_keys = True)

os.chdir(orig_dir)
