from Garfield import (
    ComponentConstant, MediumSilicon, Sensor, SetDefaultStyle, TrackHeed)

SetDefaultStyle()

si = MediumSilicon()

width = 100.e-4

# Make a component.
cmp = ComponentConstant()
cmp.SetArea(0., -10., -10., width, 10., 10.)
cmp.SetMedium(si)
cmp.SetElectricField(100., 0., 0.)

# Make a sensor.
sensor = Sensor(cmp)

# Set up HEED.
track = TrackHeed(sensor)
track.SetParticle("p")
track.SetMomentum(120.e9)
track.Initialise(si, True)
dedx = track.GetStoppingPower()
print(dedx)
