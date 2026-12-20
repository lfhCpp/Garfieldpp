#pragma once
#include "Garfield/MicroscopicDrift.hh"
namespace Garfield::BatchDetail {
class DeviceDrift {
 public:
  virtual ~DeviceDrift() = default;
  virtual void Run(std::vector<MicroscopicBatch::Electron>& electrons,
                   double end) = 0;
};
std::unique_ptr<DeviceDrift> MakeDeviceDrift(MediumMagboltz&, ComponentComsol&,
                                             const MicroscopicBatch&);
}  // namespace Garfield::BatchDetail
