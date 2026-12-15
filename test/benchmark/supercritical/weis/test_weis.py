"""
1-D problems of Weis et al. (2014)
"""

import argparse
import os
import sys

import matplotlib
matplotlib.use('Agg')

from credo.systest import SciBenchmarkTest

from credo.jobrunner import SimpleJobRunner
from credo.t2model import T2ModelRun, T2ModelResult
from credo.waiwera import WaiweraModelRun
from credo.modelresult import DigitisedOneDFieldResult

import credo.reporting.standardReports as sReps
from credo.reporting import getGenerators

from credo.systest import FieldWithinTolTC, OneDSolutionWithinTolTC

from mulgrids import mulgrid
from numpy import polyval

import matplotlib.pyplot as plt
from matplotlib import rcParams
rcParams['mathtext.default'] = 'regular'

import numpy as np
from docutils.core import publish_file

parser = argparse.ArgumentParser()
parser.add_argument("-np", type = int, default = 1, help = "number of processes")
parser.add_argument("-d", "--docker", action = "store_true",
                    help = "run via Docker (waiwera-dkr)")
args = parser.parse_args()
mpi = args.np > 1 and not args.docker
simulator = 'waiwera-dkr -np %d' % args.np if args.docker else 'waiwera'

model_name = 'weis'

def AUTOUGH2_liquid_saturation(mResult, index):
    sv = mResult.getFieldAtOutputIndex('Gas saturatio', index)
    return 1. - sv

AUTOUGH2_FIELDMAP = {
    'Pressure': 'Pressure',
    'Temperature': 'Temperature',
    'Liquid saturation': AUTOUGH2_liquid_saturation}

WAIWERA_FIELDMAP = {
    'Pressure': 'fluid_pressure',
    'Temperature': 'fluid_temperature',
    'Liquid saturation': 'fluid_liquidlike_fraction'}

model_dir = './run'
data_dir = './data'
t2geo_filename = os.path.join(model_dir, 'g' + model_name + '.dat')
geo = mulgrid(t2geo_filename)
map_out_bdy = list(range(0, geo.num_blocks))

test_fields = ['Pressure', 'Temperature']
field_scale = {'Pressure': 1e6, 'Temperature': 1., 'Liquid saturation': 1.}
field_unit = {'Pressure': 'MPa', 'Temperature': '$\degree$C', 'Liquid saturation': ''}
field_colour = {'Pressure': 'r', 'Temperature': 'b', 'Liquid saturation': 'r'}
field_tols = {"Pressure": 0.04, "Temperature": 0.12, 'Liquid saturation': 0.06}

run_names = ['4a', '4b', '4c', '4d', '4e', '4f', '5a', '5c']

weis_test = SciBenchmarkTest(model_name + "_test", nproc = args.np)
weis_test.description = """1-D problems of Weis et al. (2014)
"""

for run_index, run_name in enumerate(run_names):
    run_base_name = model_name + '_' + run_name
    run_filename = run_base_name + '.json'
    model_run = WaiweraModelRun(run_name, run_filename,
                                fieldname_map = WAIWERA_FIELDMAP,
                                simulator = simulator,
                                basePath = os.path.realpath(model_dir))
    model_run.jobParams['nproc'] = args.np
    weis_test.mSuite.addRun(model_run, run_name)

weis_test.setupEmptyTestCompsList()

AUTOUGH2_result = {}
sim = 'CSMP'
digitised_result = {}

for run_index, run_name in enumerate(run_names):
    run_base_name = model_name + '_' + run_name
    results_filename = os.path.join(model_dir, run_base_name + ".listing")
    AUTOUGH2_result[run_name] = T2ModelResult("AUTOUGH2", results_filename,
                                          geo_filename = t2geo_filename,
                                          fieldname_map = AUTOUGH2_FIELDMAP,
                                          ordering_map = map_out_bdy)
    weis_test.addTestComp(run_index, "AUTOUGH2 %s" % run_name,
                          FieldWithinTolTC(fieldsToTest = test_fields,
                                           fieldTols = field_tols,
                                           expected = AUTOUGH2_result[run_name],
                                           testOutputIndex = -1))

    run_test_fields = test_fields[:]
    if run_name.startswith('5'): run_test_fields.append('Liquid saturation')
    for field_name in run_test_fields:
        data_filename = '_'.join((model_name, 'fig', run_name, field_name))
        data_filename = data_filename.lower().replace(' ', '_')
        data_filename = os.path.join(data_dir, data_filename + '.dat')
        result = DigitisedOneDFieldResult(sim, data_filename, field_name, -1)
        result.data[:,0] *= 1.e3 # km
        result.data[:,1] *= field_scale[field_name]
        digitised_result[run_name, field_name] = result
        weis_test.addTestComp(run_index, ' '.join((sim, field_name)),
                              OneDSolutionWithinTolTC(
                                  fieldsToTest = [field_name],
                                  fieldTols = field_tols,
                                  expected = result,
                                  maxCoordinate = 2000,
                                  logCoordinate = False,
                                  testOutputIndex = -1))

jrunner = SimpleJobRunner(mpi = mpi)
testResult, mResults = weis_test.runTest(jrunner, createReports = True)

x = [col.centre[0] for col in geo.columnlist]

for run_index, run_name in enumerate(run_names):
    fig, ax0 = plt.subplots()
    ax1 = ax0.twinx()
    ax = [ax1, ax0]
    for ifield, field_name in enumerate(test_fields):
        scale = field_scale[field_name] if field_name in field_scale else 1.
        unit = field_unit[field_name] if field_name in field_scale else ''
        result = weis_test.mSuite.resultsList[run_index]
        var = result.getFieldAtOutputIndex(field_name, -1) / scale
        ax[ifield].plot(x, var, '-', color = field_colour[field_name],
                        zorder = 2, label = 'Waiwera')
        var = AUTOUGH2_result[run_name].getFieldAtOutputIndex(field_name, -1) / scale
        ax[ifield].plot(x, var, ':', color = field_colour[field_name],
                        label = 'AUTOUGH2', zorder = 0)
        result = digitised_result[run_name, field_name]
        xd = result.getCoordinates()
        var = result.getFieldAtOutputIndex(field_name, -1) / scale
        ax[ifield].plot(xd, var, '--', color = field_colour[field_name],
                        label = 'CSMP++', zorder = 1)
        ax[ifield].set_ylabel(field_name + ' (' + unit + ')')
    plt.xlabel('x (m)')
    plt.title('Fig. ' + run_name)
    img_filename_base = '_'.join((model_name, field_name, run_name))
    img_filename_base = img_filename_base.replace(' ', '_')
    img_filename = os.path.join(weis_test.mSuite.runs[run_index].basePath,
                                weis_test.mSuite.outputPathBase,
                                img_filename_base)
    plt.legend(loc = 'best')
    plt.tight_layout(pad = 3.)
    plt.savefig(img_filename + '.png', dpi = 300)
    plt.savefig(img_filename + '.pdf')
    plt.clf()
    weis_test.mSuite.analysisImages.append(img_filename + '.png')

    if run_name.startswith('5'):
        field_name = 'Liquid saturation'
        fig, ax = plt.subplots()
        result = weis_test.mSuite.resultsList[run_index]
        var = result.getFieldAtOutputIndex(field_name, -1)
        ax.plot(x, var, '-', color = field_colour[field_name],
                zorder = 2, label = 'Waiwera')
        var = AUTOUGH2_result[run_name].getFieldAtOutputIndex(field_name, -1)
        ax.plot(x, var, ':', color = field_colour[field_name],
                        label = 'AUTOUGH2', zorder = 0)
        result = digitised_result[run_name, field_name]
        xd = result.getCoordinates()
        var = result.getFieldAtOutputIndex(field_name, -1)
        ax.plot(xd, var, '--', color = field_colour[field_name],
                label = 'CSMP++', zorder = 1)
        ax.set_xlabel('x (m)')
        ax.set_ylabel(field_name + ' (' + unit + ')')
        fig_name = '5b' if run_name == '5a' else '5d'
        plt.title('Fig. ' + fig_name)
        img_filename_base = '_'.join((model_name, field_name, fig_name))
        img_filename_base = img_filename_base.replace(' ', '_')
        img_filename = os.path.join(weis_test.mSuite.runs[run_index].basePath,
                                    weis_test.mSuite.outputPathBase,
                                    img_filename_base)
        plt.legend(loc = 'best')
        plt.tight_layout(pad = 3.)
        plt.savefig(img_filename + '.png', dpi = 300)
        plt.savefig(img_filename + '.pdf')
        plt.clf()
        weis_test.mSuite.analysisImages.append(img_filename + '.png')

# generate report:

for rGen in getGenerators(["RST"], weis_test.outputPathBase):
    report_filename = os.path.join(weis_test.outputPathBase,
                     "%s-report.%s" % (weis_test.testName, rGen.stdExt))
    sReps.makeSciBenchReport(weis_test, mResults, rGen, report_filename)
    html_filename = os.path.join(weis_test.outputPathBase,
                     "%s-report.%s" % (weis_test.testName, 'html'))
    html = publish_file(source_path = report_filename,
                        destination_path = html_filename,
                        writer_name = "html")
