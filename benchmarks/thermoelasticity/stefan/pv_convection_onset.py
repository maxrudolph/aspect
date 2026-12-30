"""ParaView view of the convection onset models (stefan_convection_onset*.prm).

A view of the temperature in the deforming mesh. For the thermoelastic
runs (which have the stress fields ve_stress_*), a second view below it
shows the elastic stress difference sigma_xx - sigma_yy (in MPa), the
stress in the lid. All output fields (including viscosity and density) are
loaded, so the coloring can be switched in the GUI.

Run in the ParaView GUI, locally or as a client of a pvserver:
    paraview --url=cs://localhost:11111 --script=pv_convection_onset.py
Set PV_BASE to the directory that holds the output directories (default:
the benchmark directory on shasta), and PV_RUN to the output directory of
the run (default: output-stefan_convection_onset).
"""
import os

from paraview.simple import *

base = os.environ.get(
    "PV_BASE",
    "/work/max/sw/aspect-thermoelasticity/benchmarks/thermoelasticity/stefan/")
run = os.environ.get("PV_RUN", "output-stefan_convection_onset")

# Rendering on shasta fails (no X), so render on the client.
GetSettingsProxy('RenderViewSettings').RemoteRenderThreshold = 1e6

reader = PVDReader(registrationName=run, FileName=os.path.join(base, run, "solution.pvd"))

view = GetActiveViewOrCreate('RenderView')
view.InteractionMode = '2D'
view.OrientationAxesVisibility = 0

display = Show(reader, view)
ColorBy(display, ('POINTS', 'T'))
lut = GetColorTransferFunction('T')
lut.ApplyPreset('Inferno (matplotlib)', True)
lut.RescaleTransferFunction(100.0, 273.0)
lut.AutomaticRescaleRangeMode = 'Never'
display.SetScalarBarVisibility(view, True)

time_label = PythonAnnotation(registrationName='time label', Input=reader)
time_label.Expression = '"t = %.2f Myr" % (t_value/1e6)'
d_tl = Show(time_label, view)
d_tl.WindowLocation = 'Upper Center'

# For the thermoelastic runs: sigma_xx - sigma_yy in a second view below,
# with a linked camera.
reader.UpdatePipelineInformation()
if 've_stress_xx' in reader.PointData.keys():
    stress = Calculator(registrationName='sigma_xx - sigma_yy (MPa)', Input=reader)
    stress.ResultArrayName = 've_stress_diff'
    stress.Function = '(ve_stress_xx - ve_stress_yy)/1e6'
    layout = GetLayout(view)
    layout.SplitVertical(0, 0.5)
    stress_view = CreateView('RenderView')
    AssignViewToLayout(view=stress_view, layout=layout, hint=2)
    stress_view.InteractionMode = '2D'
    stress_view.OrientationAxesVisibility = 0
    d_stress = Show(stress, stress_view)
    ColorBy(d_stress, ('POINTS', 've_stress_diff'))
    s_lut = GetColorTransferFunction('ve_stress_diff')
    s_lut.ApplyPreset('Cool to Warm', True)
    s_lut.AutomaticRescaleRangeMode = 'Never'
    s_lut.RescaleTransferFunction(-5.0, 5.0)
    d_stress.SetScalarBarVisibility(stress_view, True)
    AddCameraLink(view, stress_view, 'camera T-stress')

# Start at the last output.
scene = GetAnimationScene()
scene.UpdateAnimationUsingDataTimeSteps()
if reader.TimestepValues:
    scene.AnimationTime = reader.TimestepValues[-1]

SetActiveSource(reader)
view.ResetCamera()
Render(view)
for other_view in GetRenderViews():
    if other_view is not view:
        other_view.ResetCamera()
        Render(other_view)

save_prefix = os.environ.get("PV_SAVE")
if save_prefix:
    SaveScreenshot(save_prefix + "-onset.png", view, ImageResolution=[1600, 600])
