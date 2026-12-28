"""Exercise ObsPyck's NonLinLoc I/O without opening a window or running NLLoc."""
from io import BytesIO
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase
from unittest.mock import Mock, patch

from obspy import UTCDateTime, read_events

from obspyck import obspyck as app
from obspyck.event_helper import Catalog, Event, Pick


ELLIPSOID = (
    "QML_ConfidenceEllipsoid semiMajorAxisLength 1.75 "
    "semiMinorAxisLength 0.4 semiIntermediateAxisLength 0.6 "
    "majorAxisPlunge 62.3 majorAxisAzimuth 99.9 majorAxisRotation 41.4")
HEADER = """SIGNATURE "test NLLoc:v6 01Jan2020 00h00m00"
HYPOCENTER x 4400 y 5300 z 5
GEOGRAPHIC  OT 2020 01 01 00 00 00.0 Lat 48 Long 11 Depth 5
QUALITY Pmax 1 MFmin 0 MFmax 1 RMS 0.2 Nphs 1 Gap 180
STATISTICS ExpectX 0 Y 0 Z 5 CovXX 1 XY 0 XZ 0 YY 1 YZ 0 ZZ 1 EllAz1 0 Dip1 0 Len1 0.4 Az2 90 Dip2 0 Len2 0.6 Len3 1.75
"""


class TestNLLoc(TestCase):
    getPick = app.ObsPyck.getPick

    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)
        self.catalog = Catalog()
        self.event = Event()
        self.catalog.append(self.event)
        self.error = Mock()
        self.username = "test"
        self.widgets = Mock()
        self.update_origin_azimuthal_gap = Mock()

    def pick(self, channel, seconds=9.5):
        pick = Pick(seed_string="XX.TEST.00." + channel, phase_hint="P")
        pick.time = UTCDateTime(2020, 1, 1) + seconds
        pick.time_errors.uncertainty = 0.05
        self.event.picks.append(pick)
        return pick

    def load(self, component="HHZ", ellipsoid="", prior=False, quality=9):
        summary = self.folder / "last.hyp"
        (self.folder / "last.in").write_text("LOCFILES obs NLLOC_OBS model out\n")
        summary.write_text(
            HEADER + ellipsoid + "\n"
            "PHASE ID Ins Cmp On Pha FM Date HrMn Sec Err ErrMag Coda Amp Per "
            + ("PriorWt " if prior else "") + "> TTpred Res Weight\n"
            f"TEST ? {component} I P U 20200101 0000 9.5000 GAU 0.05 -1 -1 -1 "
            + ("1.0 " if prior else "") +
            f"> 9.4 0.1 0.75 1 2 0 12 130 131 45 {quality} 0\nEND_PHASE\n")
        files = dict(summary=str(summary), scatter="unused")
        with patch.dict(app.PROGRAMS["nlloc"], files=files), \
                patch.object(app, "gk2lonlat", return_value=(11., 48.)), \
                patch.object(app, "readNLLocScatter", return_value=None):
            app.ObsPyck.loadNLLocOutput(self)
        return self.event.origins[0]

    def test_write_component(self):
        self.pick("HHN")
        self.pick("HHZ")
        self.pick("")
        rows = app.ObsPyck.dicts2NLLocPhases(self).splitlines()
        self.assertEqual([row.split()[2] for row in rows], ["HHN", "HHZ", "?"])

    def test_channel_and_pick_id(self):
        other = self.pick("HHN")
        wanted = self.pick("HHZ")
        arrival, = self.load().arrivals
        self.assertEqual(arrival.pick_id, wanted.resource_id)
        self.assertEqual(wanted.polarity, "positive")
        self.assertIsNone(other.polarity)

    def test_component_suffix_and_prior_weight(self):
        self.pick("HHN")
        wanted = self.pick("HHZ")
        arrival, = self.load("Z", prior=True).arrivals
        self.assertEqual(arrival.pick_id, wanted.resource_id)
        self.assertAlmostEqual(arrival.time_residual, 0.1)
        self.assertAlmostEqual(arrival.time_weight, 0.75)
        self.assertAlmostEqual(arrival.takeoff_angle, 45.)

    def test_unknown_component(self):
        wanted = self.pick("HHZ")
        arrival, = self.load("?").arrivals
        self.assertEqual(arrival.pick_id, wanted.resource_id)

    def test_duplicate_channel_uses_observation_time(self):
        self.pick("HHZ", seconds=8.)
        wanted = self.pick("HHZ", seconds=9.50004)
        arrival, = self.load().arrivals
        self.assertEqual(arrival.pick_id, wanted.resource_id)

    def test_ambiguous_pick_is_not_guessed(self):
        self.pick("HHN")
        self.pick("HHZ")
        origin = self.load("?")
        self.assertFalse(origin.arrivals)
        self.assertEqual(origin.quality.used_phase_count, 0)
        self.error.assert_called()

    def test_fill_missing_full_channel(self):
        pick = self.pick("")
        arrival, = self.load("HHZ").arrivals
        self.assertEqual(pick.waveform_id.channel_code, "HHZ")
        self.assertEqual(arrival.pick_id, pick.resource_id)

    def test_missing_channel_does_not_override_time_conflict(self):
        pick = self.pick("", seconds=8.)
        self.assertFalse(self.load("HHZ").arrivals)
        self.assertFalse(pick.waveform_id.channel_code)

    def test_indistinguishable_networks_are_not_guessed(self):
        self.pick("HHZ")
        other = self.pick("HHZ")
        other.waveform_id.network_code = "YY"
        self.assertFalse(self.load().arrivals)
        self.error.assert_called()

    def test_unreliable_ray_angle(self):
        self.pick("HHZ")
        arrival, = self.load(prior=True, quality=0).arrivals
        self.assertIsNone(arrival.takeoff_angle)
        self.assertEqual(arrival.azimuth, 130.)

    def test_conflicting_channel_is_not_used(self):
        self.pick("BHZ")
        self.assertFalse(self.load("HHZ").arrivals)
        self.error.assert_called()

    def test_ellipsoid_round_trip(self):
        self.pick("HHZ")
        self.load(ellipsoid=ELLIPSOID)
        buf = BytesIO()
        self.catalog.write(buf, format="QUAKEML", nsmap=app.NSMAP)
        buf.seek(0)
        event = read_events(buf, format="QUAKEML")[0]
        uncertainty = event.origins[0].origin_uncertainty
        ell = uncertainty.confidence_ellipsoid
        self.assertEqual(ell.semi_major_axis_length, 1750.)
        self.assertEqual(ell.semi_intermediate_axis_length, 600.)
        self.assertEqual(ell.semi_minor_axis_length, 400.)
        self.assertEqual(ell.major_axis_plunge, 62.3)
        self.assertEqual(ell.major_axis_azimuth, 99.9)
        self.assertEqual(ell.major_axis_rotation, 41.4)
        self.assertEqual(uncertainty.preferred_description, "confidence ellipsoid")
        self.assertEqual(event.origins[0].arrivals[0].pick_id,
                         event.picks[0].resource_id)

    def test_missing_or_invalid_ellipsoid(self):
        self.pick("HHZ")
        for line in ("", "QML_ConfidenceEllipsoid incomplete",
                     ELLIPSOID.replace("1.75", "-1"),
                     ELLIPSOID.replace("1.75", "nan")):
            with self.subTest(line=line):
                ou = self.load(ellipsoid=line).origin_uncertainty
                self.assertIsNone(ou.confidence_ellipsoid)
                self.assertEqual(ou.preferred_description, "uncertainty ellipse")
