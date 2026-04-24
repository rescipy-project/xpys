import json
import re
from zipfile import ZipFile
import numpy as np
from nexusformat.nexus import *
import xml.etree.ElementTree as ET

def ea2nexus(filename,
             integrate=True,
             sample_name="",
             sample_temperature=300,
             sample_bias=0,
             xray_source_name="",
             ups_source_name=""):

    nxroot = NXroot()

    with ZipFile(filename) as zf:

        for file in sorted(zf.namelist()):

            if file.endswith('.xml'):
                 with zf.open(file) as f:
                     tree = ET.parse(f)
                     root = tree.getroot()

        for file in sorted(zf.namelist()):

            if not file.endswith('.json'):
                continue

            try:
                with zf.open(file) as f: data = json.load(f)
            except:
                continue
            data_json = capitalize_keys(data)

            region_name, suffix = file[:-5].split('#id#')

            if "_SUM" in suffix:
                is_sum = True
                region_id, spectrum = suffix.split('_SUM')
                spectrum = "SUM" + spectrum.replace("#", "")
            elif "#a#" in suffix:
                is_sum = False
                region_id, spectrum = suffix.split('#a#')
                spectrum = "a" + spectrum.replace("#", "")
            else:
                continue

            # Get updated region name from XML file
            sequence_label = data_json["Region"]["SequenceId"]
            for sequence in root:
                if sequence.attrib['label']==sequence_label:
                    for region in sequence:
                        if region.attrib['id']==region_id:
                            region_name = region.attrib['label']

            # Add region ID to JSON data
            data_json["Region"]["RegionId"] = region_id
            try:
                recipe_label = data_json["Region"]["RecipeId"]
            except KeyError:
                pass

            entry = region_name + "_" + region_id
            entry = re.sub('[^0-9a-zA-Z]+', '_', entry)
            spectrum = re.sub('[^0-9a-zA-Z]+', '_', spectrum)

            if entry not in nxroot:
                nxroot[entry] = create_nxentry(data_json,
                                               integrate=integrate,
                                               sample_name=sample_name,
                                               sample_temperature=sample_temperature,
                                               sample_bias=sample_bias,
                                               xray_source_name=xray_source_name,
                                               ups_source_name=ups_source_name
                                               )

            # Get number of iterations from SUM
            if is_sum:
                nxroot[entry]['title'].iterations = data_json["Region"]["Iterations"]['Value']

            nxdata = nxroot[entry]['data']
            nxdata[spectrum] = create_nxfield(data_json, integrate=integrate)
            if is_sum or 'signal' not in nxdata.attrs:
                nxdata.attrs['signal'] = spectrum

            print("Entry: {}.{}".format(entry, spectrum))

    print("Conversion done.")
    return nxroot

# Helper function to convert scalar fields with optional units
def make_field(obj, name):
    if isinstance(obj, dict) and 'Value' in obj:
        field = NXfield(obj['Value'], name=name)
        if 'Unit' in obj and obj['Unit']:
            field.attrs['units'] = obj['Unit']
        return field
    else:
        return NXfield(obj, name=name)

def iso_time(data, field):
    if data["Region"]["MacroDate"] is None:
        return "1970-01-01T00::00::00"
    dd, mm, yyyy = data["Region"]["MacroDate"].split(".")
    date = "-".join([yyyy, mm, dd])
    time = data["Region"][field]
    return date+"T"+time

def capitalize_keys(obj):
    if isinstance(obj, dict):
        return {k[:1].upper() + k[1:]: capitalize_keys(v) for k, v in obj.items()}
    elif isinstance(obj, list):
        return [capitalize_keys(item) for item in obj]
    else:
        return obj

def create_nxfield(data, integrate=True):

    spectrum = np.array(data["Spectrum"])
    if integrate:
        spectrum = np.sum(spectrum, axis=0)

    #Normalize counts
    spectrum = np.round(spectrum/float(data['Region']['Dwell']['Value'])/float(data['Region']['Iterations']['Value'])).astype(np.int64)

    field = NXfield(spectrum)

    field.long_name = "Intensity"
    field.units = "cps"

    return field

def create_nxentry(data,
                   integrate=True,
                   sample_name="",
                   sample_temperature=300,
                   sample_bias=0,
                   xray_source_name="",
                   ups_source_name=""
                   ):

    # Check method
    ExcitationEnergy = data['Region']['ExcitationEnergy']['Value']
    if ExcitationEnergy > 100:
        method = "XPS"
    else:
        method = "UPS"

    # Check energy scan mode
    if data["Region"]["Acquisition"] == "Scan":
        energy_scan_mode = "sweep"
    elif data["Region"]["Acquisition"] == "Fixed":
        energy_scan_mode = "fix"
    else:
        energy_scan_mode = ""

    # Build NeXus structure
    entry = NXgroup(name=data["Region"]["Name"], nxclass='NXentry', compression='gzip')
    entry['title'] = data["Region"]["Name"]
    try:
        entry['title'].recipe_label = data["Region"]["RecipeId"]
    except KeyError:
        pass
    entry['title'].sequence_label = data["Region"]["SequenceId"]
    entry['title'].region_id = data["Region"]["RegionId"]
    entry['title'].iterations = data["Region"]["Iterations"]['Value']
    entry['title'].description = data["Region"]["Description"]
    entry['title'].acquisition = data["Region"]["Acquisition"]

    entry['start_time'] = iso_time(data, "MacroStartTime")
    entry['end_time'] = iso_time(data, "MacroEndTime")
    entry['definition'] = 'NXmpes'
    entry['definition'].version = ''

    # Instrument group
    instrument = NXinstrument()
    instrument['energy_resolution'] = ''
    instrument['energy_resolution'].units = 'eV'

    # Source group
    source = NXsource()
    if method == "XPS":
        source['type'] = 'Fixed Tube X-ray'
        source['name'] = ''
        source['probe'] = 'x-ray'
        entry['method'] = 'X-ray photoelectron spectroscopy (XPS)'
    elif method == "UPS":
        source['type'] = 'UV Plasma Source'
        source['name'] = ''
        source['probe'] = 'ultraviolet'
        entry['method'] = 'ultraviolet photoelectron spectroscopy (UPS)'
    instrument['source'] = source

    # Beam group
    beam = NXbeam()
    beam['incident_energy'] = ExcitationEnergy
    beam['incident_energy'].units = data['Region']['ExcitationEnergy']['Unit']
    instrument['beam'] = beam

    # Analyser group
    analyser = NXinstrument()
    analyser['description'] = 'PREVAC EA15'
    analyser['description'].polarization = data["Region"]["Polarization"]
    analyser['description'].run_mode = data["Region"]["RunMode"]
    analyser['description'].setup = data["Region"]["Setup"]
    analyser['description'].lens_mode = data["Region"]["LensMode"]
    analyser['description'].energy_mode = data["Region"]["EnergyMode"]
    analyser['description'].offset = data["Region"]["Offset"]["Value"]
    analyser['description'].offset_ep = data["Region"]["OffsetEp"]["Value"]

    analyser['work_function'] = 0.0

    # Collection Column subgroup
    collectioncolumn = NXinstrument()
    LensMode = data['Region']['LensMode']
    scheme = ''
    if LensMode.startswith('Transmission'):
        scheme = 'Standard'
    if LensMode.startswith('Angular'):
         scheme = 'Angular dispersive'
    collectioncolumn['scheme'] = 'hemispherical'
    analyser['collectioncolumn'] = collectioncolumn

    energydispersion = NXinstrument()
    energydispersion['scheme'] = scheme
    energydispersion['pass_energy'] = data['Region']['PassEnergy']['Value']
    energydispersion['pass_energy'].units = data['Region']['PassEnergy']['Unit']
    energydispersion['energy_scan_mode'] = energy_scan_mode

    aperture = NXaperture()
    slit = data['Region']['Slit']
    if slit.startswith("S"):
        aperture['shape'] = 'straight'
        aperture['size'] = float(slit[2:5])
    elif slit.startswith("C"):
        aperture['shape'] = 'circle'
        aperture['size'] = float(slit[2:5])
    else:
        aperture['shape'] = 'circle'
        aperture['size'] = float(slit[1:])

    aperture['description'] = 'slit'
    aperture['Slit'] = slit
    aperture['SlitNr'] = data['Region']['SlitNr']['Value']
    aperture['SlitPos'] = data['Region']['SlitPos']['Value']
    aperture['OffsetSlit'] = data['Region']['OffsetSlit']['Value']
    energydispersion['aperture'] = aperture

    analyser['energydispersion'] = energydispersion

    # Detector
    detector = NXdetector()
    for key, val in data['Detector'].items():
        detector[key] = make_field(val, name=key)
    detector['amplifier_type'] = 'MCP'
    detector['detector_type'] = data['Detector']['Type']
    detector['dwell_time'] = data['Region']['Dwell']['Value']
    detector['dwell_time'].units = data['Region']['Dwell']['Unit']
    detector['step'] = data['Region']['Step']['Value']
    detector['step'].units = data['Region']['Step']['Unit']
    detector['y_scale_max'] = data['Region']['YScaleMax']['Value']
    detector['y_scale_max'].units = data['Region']['YScaleMax']['Unit']
    detector['y_scale_min'] = data['Region']['YScaleMin']['Value']
    detector['y_scale_min'].units = data['Region']['YScaleMin']['Unit']

    analyser['detector'] = detector

    instrument['analyser'] = analyser

    # Add manipulator
    manipulator = NXinstrument()
    manipulator['sample_bias'] = sample_bias
    manipulator['sample_bias'].units = 'V'
    manipulator['sample_temperature'] = sample_temperature
    manipulator['sample_temperature'].units = 'K'
    instrument['manipulator'] = manipulator

    # Add instrument to entry
    entry['instrument'] = instrument

    # Sample information
    sample = NXsample()
    sample['name'] = sample_name
    sample['temperature'] = sample_temperature
    sample['temperature'].units = 'K'
    entry['sample'] = sample

    # Add a data group
    nxdata = NXdata()

    if integrate:
        nxdata.attrs['axes'] = ['energy']
        nxdata.attrs['energy_indices'] = 0
    else:
        if analyser['description'].lens_mode == 'Transmission':
            dim = 'distance'
        else:
            dim = 'angle'
        dim_axis = np.linspace(data['Region']['YScaleMin']['Value'], data['Region']['YScaleMax']['Value'], data['Data']['YSize']['Value'])
        nxdata[dim] = NXfield(dim_axis, name=dim)
        nxdata.attrs['axes'] = [dim, 'energy']
        nxdata.attrs['energy_indices'] = 1
        nxdata.attrs[dim+'_indices'] = 0

    energy_axis = np.linspace(data['Region']['HighEnergy']['Value'], data['Region']['LowEnergy']['Value'], data['Data']['XSize']['Value'])
    nxdata['energy'] = NXfield(energy_axis, name='energy')
    nxdata['energy'].long_name = data["Region"]["EnergyMode"] + " " + "energy"
    nxdata['energy'].units = "eV"

    entry['data'] = nxdata

    return entry
'''
def json2nxentry(data_json,
                 integrate=True,
                 sample_name="",
                 sample_temperature=300,
                 sample_bias=0,
                 xray_source_name="",
                 ups_source_name=""
):

    # Check method
    ExcitationEnergy = data['Region']['ExcitationEnergy']['Value']
    if ExcitationEnergy > 100:
        method = "XPS"
    else:
        method = "UPS"

    # Check energy scan mode
    if data["Region"]["Acquisition"] == "Scan":
        energy_scan_mode = "sweep"
    elif data["Region"]["Acquisition"] == "Fixed":
        energy_scan_mode = "fix"
    else:
        energy_scan_mode = ""

    # Build NeXus structure
    entry = NXgroup(name=data["Region"]["Name"], nxclass='NXentry', compression='gzip')
    entry['title'] = data["Region"]["Name"]
    try:
        entry['title'].recipe_id = data["Region"]["RecipeId"]
    except KeyError:
        pass
    entry['title'].sequence_id = data["Region"]["SequenceId"]
    entry['title'].iterations = data["Region"]["Iterations"]['Value']
    entry['title'].description = data["Region"]["Description"]
    entry['title'].acquisition = data["Region"]["Acquisition"]

    entry['start_time'] = iso_time(data, "MacroStartTime")
    entry['end_time'] = iso_time(data, "MacroEndTime")
    entry['definition'] = 'NXmpes'
    entry['definition'].version = ''

    # Instrument group
    instrument = NXinstrument()
    instrument['energy_resolution'] = ''
    instrument['energy_resolution'].units = 'eV'

    # Source group
    source = NXsource()
    if method == "XPS":
        source['type'] = 'Fixed Tube X-ray'
        source['name'] = ''
        source['probe'] = 'x-ray'
        entry['method'] = 'X-ray photoelectron spectroscopy (XPS)'
    elif method == "UPS":
        source['type'] = 'UV Plasma Source'
        source['name'] = ''
        source['probe'] = 'ultraviolet'
        entry['method'] = 'ultraviolet photoelectron spectroscopy (UPS)'
    instrument['source'] = source

    # Beam group
    beam = NXbeam()
    beam['incident_energy'] = ExcitationEnergy
    beam['incident_energy'].units = data['Region']['ExcitationEnergy']['Unit']
    instrument['beam'] = beam

    # Analyser group
    analyser = NXinstrument()
    analyser['description'] = 'PREVAC EA15'
    analyser['description'].polarization = data["Region"]["Polarization"]
    analyser['description'].run_mode = data["Region"]["RunMode"]
    analyser['description'].setup = data["Region"]["Setup"]
    analyser['description'].lens_mode = data["Region"]["LensMode"]
    analyser['description'].energy_mode = data["Region"]["EnergyMode"]
    analyser['description'].offset = data["Region"]["Offset"]["Value"]
    analyser['description'].offset_ep = data["Region"]["OffsetEp"]["Value"]

    analyser['work_function'] = 0.0

    # Collection Column subgroup
    collectioncolumn = NXinstrument()
    LensMode = data['Region']['LensMode']
    scheme = ''
    if LensMode.startswith('Transmission'):
        scheme = 'Standard'
    if LensMode.startswith('Angular'):
         scheme = 'Angular dispersive'
    collectioncolumn['scheme'] = 'hemispherical'
    analyser['collectioncolumn'] = collectioncolumn

    energydispersion = NXinstrument()
    energydispersion['scheme'] = scheme
    energydispersion['pass_energy'] = data['Region']['PassEnergy']['Value']
    energydispersion['pass_energy'].units = data['Region']['PassEnergy']['Unit']
    energydispersion['energy_scan_mode'] = energy_scan_mode

    aperture = NXaperture()
    slit = data['Region']['Slit']
    if slit.startswith("S"):
        aperture['shape'] = 'straight'
        aperture['size'] = float(slit[2:5])
    elif slit.startswith("C"):
        aperture['shape'] = 'circle'
        aperture['size'] = float(slit[2:5])
    else:
        aperture['shape'] = 'circle'
        aperture['size'] = float(slit[1:])

    aperture['description'] = 'slit'
    aperture['Slit'] = slit
    aperture['SlitNr'] = data['Region']['SlitNr']['Value']
    aperture['SlitPos'] = data['Region']['SlitPos']['Value']
    aperture['OffsetSlit'] = data['Region']['OffsetSlit']['Value']
    energydispersion['aperture'] = aperture

    analyser['energydispersion'] = energydispersion

    # Detector
    detector = NXdetector()
    for key, val in data['Detector'].items():
        detector[key] = make_field(val, name=key)
    detector['amplifier_type'] = 'MCP'
    detector['detector_type'] = data['Detector']['Type']
    detector['dwell_time'] = data['Region']['Dwell']['Value']
    detector['dwell_time'].units = data['Region']['Dwell']['Unit']
    detector['step'] = data['Region']['Step']['Value']
    detector['step'].units = data['Region']['Step']['Unit']
    detector['y_scale_max'] = data['Region']['YScaleMax']['Value']
    detector['y_scale_max'].units = data['Region']['YScaleMax']['Unit']
    detector['y_scale_min'] = data['Region']['YScaleMin']['Value']
    detector['y_scale_min'].units = data['Region']['YScaleMin']['Unit']

    analyser['detector'] = detector

    instrument['analyser'] = analyser

    # Add manipulator
    manipulator = NXinstrument()
    manipulator['sample_bias'] = sample_bias
    manipulator['sample_bias'].units = 'V'
    manipulator['sample_temperature'] = sample_temperature
    manipulator['sample_temperature'].units = 'K'
    instrument['manipulator'] = manipulator

    # Add instrument to entry
    entry['instrument'] = instrument

    # Sample information
    sample = NXsample()
    sample['name'] = sample_name
    sample['temperature'] = sample_temperature
    sample['temperature'].units = 'K'
    entry['sample'] = sample

    # Add a data group
    nxdata = NXdata()

    spectrum = np.array(data["Spectrum"])
    if integrate:
        spectrum = np.sum(spectrum, axis=0)
        nxdata.attrs['axes'] = ['energy']
        nxdata.attrs['energy_indices'] = 0
    else:
        angle_axis = np.linspace(data['Region']['YScaleMin']['Value'], data['Region']['YScaleMax']['Value'], data['Data']['YSize']['Value'])
        nxdata['angle'] = NXfield(angle_axis, name='angle')
        nxdata.attrs['axes'] = ['angle', 'energy']
        nxdata.attrs['energy_indices'] = 1
        nxdata.attrs['angle_indices'] = 0
    #Normalize counts
    spectrum = np.round(spectrum/float(data['Region']['Dwell']['Value'])).astype(np.int64)

    energy_axis = np.linspace(data['Region']['HighEnergy']['Value'], data['Region']['LowEnergy']['Value'], data['Data']['XSize']['Value'])
    nxdata['energy'] = NXfield(energy_axis, name='energy')
    nxdata['energy'].long_name = data["Region"]["EnergyMode"] + " " + "energy"
    nxdata['energy'].units = "eV"

    nxdata['signal'] = NXfield(spectrum)
    nxdata.attrs['signal'] = 'signal'
    nxdata['signal'].long_name = "Intensity"
    nxdata['signal'].units = "cps"

    entry['data'] = nxdata

    return entry
'''
