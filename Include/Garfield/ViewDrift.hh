#ifndef G_VIEW_DRIFT
#define G_VIEW_DRIFT

#include <Rtypes.h>

#include <array>
#include <cstddef>
#include <map>
#include <mutex>
#include <vector>

#include "Garfield/AvalancheMicroscopicTypes.hh"
#include "Garfield/ViewBase.hh"

namespace Garfield {

enum class Particle;
/// Visualize drift lines and tracks.

class ViewDrift : public ViewBase {
 public:
  /// Constructor.
  ViewDrift();
  /// Destructor.
  ~ViewDrift() = default;

  /// Delete existing drift lines, tracks and markers.
  void Clear();

  /// Draw the drift lines.
  void Plot(const bool twod = false, const bool axis = true,
            const bool snapshot = false);
  /// Make a 2D plot of the drift lines in the current viewing plane.
  void Plot2d(const bool axis = true, const bool snapshot = false);
  /// Make a 3D plot of the drift lines.
  void Plot3d(const bool axis = true, const bool ogl = true,
              const bool snapshot = false);

  /// Draw markers (or not) at every collision along a track.
  void EnableClusterMarkers(const bool on = true) { m_drawClusters = on; }
  /// Set the size of the cluster markers (see TAttMarker).
  void SetClusterMarkerSize(const double size);
  /// Set the size of the collision markers (see TAttMarker).
  void SetCollisionMarkerSize(const double size);
  /// Draw a marker at every excitation or not.
  void EnableExcitationMarkers(const bool on = true) { m_plotExcitations = on; }
  /// Draw a marker at every ionising collision or not.
  void EnableIonisationMarkers(const bool on = true) { m_plotIonisations = on; }
  /// Draw a marker at every attachment or not.
  void EnableAttachmentMarkers(const bool on = true) { m_plotAttachments = on; }

  /// Set the colour with which to draw electron drift lines.
  void SetColourElectrons(const short col) { m_colElectron = col; }
  /// Set the colour with which to draw hole drift lines.
  void SetColourHoles(const short col) { m_colHole = col; }
  /// Set the colour with which to draw negative ion drift lines.
  void SetColourNegativeIons(const short col) { m_colNegativeIon = col; }
  /// Set the colour with which to draw ion drift lines.
  void SetColourIons(const short col) { m_colIon = col; }
  /// Set the colour with which to draw charged particle tracks.
  void SetColourTracks(const short col) { m_colTrack = col; }
  /// Set the colour with which to draw photons.
  void SetColourPhotons(const short col) { m_colPhoton = col; }
  /// Set the colour with which to draw excitation markers.
  void SetColourExcitations(const short col) { m_colExcitation = col; }
  /// Set the colour with which to draw ionisation markers.
  void SetColourIonisations(const short col) { m_colIonisation = col; }
  /// Set the colour with which to draw attachment markers.
  void SetColourAttachments(const short col) { m_colAttachment = col; }
  /// Put electron drift lines on top of the ion/hole drift lines
  void SetElectronsToFront() { m_eTop = true; }

  /// Shade the drift lines by the drift time: each line is shaded from
  /// light (early) to dark (late) within the base colour of its particle
  /// species, over the time range of the plotted lines of that species
  /// (optionally on a logarithmic scale).
  void ColourDriftLinesByTime(const bool logscale = false) {
    m_colouring = Colouring::Time;
    m_logColourScale = logscale;
  }
  /// Shade the drift lines by the local drift speed, from light (slow) to
  /// dark (fast) within the base colour of the particle species.
  void ColourDriftLinesBySpeed(const bool logscale = false) {
    m_colouring = Colouring::Speed;
    m_logColourScale = logscale;
  }
  /// Shade each drift line (and, in snapshot mode, each marker) by the
  /// weight of the particle it represents, e.g. for "super-particles"
  /// representing more than one charge carrier.
  void ColourDriftLinesByWeight(const bool logscale = false) {
    m_colouring = Colouring::Weight;
    m_logColourScale = logscale;
  }
  /// Use the plain base colour per particle species (default).
  void ColourDriftLinesBySpecies() { m_colouring = Colouring::Species; }
  /// Set the range of the shading scale explicitly (time in ns, speed in
  /// cm/ns), for all species. By default, the range is determined from the
  /// stored lines, per species.
  void SetColourScaleRange(const double vmin, const double vmax);
  /// Determine the range of the shading scale from the stored drift lines
  /// (default).
  void UnsetColourScaleRange() { m_userColourScale = false; }

  /// Set the line width (in pixels) used for drawing the drift lines.
  /// Default: 1.
  void SetDriftLineWidth(const short lw) {
    if (lw > 0) m_driftLineWidth = lw;
  }
  /// Set the transparency of the drift lines, where 0 means fully opaque
  /// (the default) and 1 fully transparent.
  void SetDriftLineTransparency(const double t) {
    m_driftLineAlpha = t <= 0. ? 1. : (t >= 1. ? 0. : 1. - t);
  }
  /// Set the line width (in pixels) used for drawing the particle tracks.
  /// Default: 2.
  void SetTrackLineWidth(const short lw) {
    if (lw > 0) m_trackLineWidth = lw;
  }
  /// Set the transparency of the particle tracks, where 0 means fully opaque
  /// (the default) and 1 fully transparent.
  void SetTrackTransparency(const double t) {
    m_trackAlpha = t <= 0. ? 1. : (t >= 1. ? 0. : 1. - t);
  }

  /// Get the number of drift lines stored.
  std::size_t GetNumberOfDriftLines() const { return m_driftLines.size(); }
  /// Retrieve the coordinates of a given drift line.
  void GetDriftLine(const std::size_t i,
                    std::vector<std::array<float, 3> >& driftLine,
                    bool& electron) const;

  // Functions used by the transport classes.
  std::size_t NewDriftLine(const Particle particle, const std::size_t np,
                           const float x0, const float y0, const float z0,
                           const float t0 = 0.f, const float w = 1.f);
  void NewChargedParticleTrack(const std::size_t np, std::size_t& id,
                               const float x0, const float y0, const float z0);

  void SetDriftLinePoint(const std::size_t iL, const std::size_t iP,
                         const float x, const float y, const float z,
                         const float t = 0.f);
  void AddDriftLinePoint(const std::size_t iL, const float x, const float y,
                         const float z, const float t = 0.f);
  void SetTrackPoint(const std::size_t iL, const std::size_t iP, const float x,
                     const float y, const float z);
  void AddTrackPoint(const std::size_t iL, const float x, const float y,
                     const float z);
  void AddExcitation(const float x, const float y, const float z);
  void AddIonisation(const float x, const float y, const float z);
  void AddAttachment(const float x, const float y, const float z);

  void AddPhoton(const float x0, const float y0, const float z0, const float x1,
                 const float y1, const float z1);

  /// Thread-safe: Add a full drift line path for a given particle.
  void AddDriftLinePath(const Particle particle,
                        const std::vector<Point>& path,
                        const std::size_t nCollPlot = 10);

  friend class ViewFEMesh;

 private:
  std::mutex m_mutex;

  struct DriftLine {
    std::vector<std::array<float, 4> > points;  ///< x, y, z [cm], t [ns].
    Particle particle;                          ///< Charge-carrier species.
    float w = 1.f;                              ///< Weight.
  };
  std::vector<DriftLine> m_driftLines;

  std::vector<std::vector<std::array<float, 3> > > m_tracks;
  std::vector<std::array<std::array<float, 3>, 2> > m_photons;

  std::vector<std::array<float, 3> > m_exc;
  std::vector<std::array<float, 3> > m_ion;
  std::vector<std::array<float, 3> > m_att;

  double m_markerSizeCluster{0.01};
  double m_markerSizeCollision{0.5};

  // Drift-line and track styling (2D). Width in pixels; alpha is the opacity
  // (1 = opaque, the default).
  short m_driftLineWidth{1};
  double m_driftLineAlpha{1.};
  short m_trackLineWidth{2};
  double m_trackAlpha{1.};

  short m_colTrack{kGreen + 3};
  short m_colPhoton{kBlue + 1};
  short m_colElectron{kOrange - 3};
  short m_colHole{kRed + 1};
  short m_colIon{kRed + 1};
  short m_colNegativeIon{kGray + 2};
  short m_colExcitation{kGreen + 3};
  short m_colIonisation{kOrange - 3};
  short m_colAttachment{kCyan + 3};

  bool m_plotExcitations{false};
  bool m_plotIonisations{false};
  bool m_plotAttachments{false};

  bool m_drawClusters{false};

  bool m_eTop{false};

  // Colouring of the drift lines: plain base colour per species (default),
  // or shades of the base colour derived from a quantity.
  enum class Colouring { Species, Time, Speed, Weight };
  Colouring m_colouring{Colouring::Species};
  bool m_logColourScale{false};
  bool m_userColourScale{false};
  double m_colourMin{0.};
  double m_colourMax{1.};

  // Base colour for a given particle species.
  short SpeciesColour(const Particle particle) const;
  // Values of the colouring quantity, for each segment of a drift line.
  std::vector<double> SegmentValues(const DriftLine& dl) const;
  // Ranges of the colouring quantity, per species (user-set, or determined
  // from the stored drift lines).
  std::map<Particle, std::pair<double, double> > ColourRanges() const;
  // Normalised value in [0, 1] within a range (linear or logarithmic).
  double NormalisedValue(const double val, const double vmin,
                         const double vmax) const;
  // Shade of a base colour, from light (u = 0) to dark (u = 1).
  static short ShadeColour(const short base, const double u);
  // Split a drift line into runs of constant shade.
  std::vector<std::pair<short, std::vector<std::array<float, 3> > > >
      ColourChunks(const DriftLine& dl, const double vmin,
                   const double vmax) const;

  bool SetPlotLimits2d();
  bool SetPlotLimits3d();
  void DrawMarkers2d(const std::vector<std::array<float, 3> >& points,
                     const short col, const double size);
  void DrawMarkers3d(const std::vector<std::array<float, 3> >& points,
                     const short col, const double size);
  // Draw the drift lines, tracks and markers as 3D primitives on the current
  // pad (the content part of Plot3d).
  void DrawContent3d(const bool snapshot);
};
}  // namespace Garfield
#endif
