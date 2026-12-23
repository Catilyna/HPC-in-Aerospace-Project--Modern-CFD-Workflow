#include "OFstream.H"
#include "argList.H"
#include "boundBox.H"
#include "triSurface.H"
#include <cmath>
#include <cstdint>
#include <string>

using namespace Foam;

struct Domain {
  double xMin, xMax;
  double yMin, yMax;
  double zMin, zMax;
};


Domain computeDomain(double Lx, double Ly, double Lz, double x0, double y0,
                     double z0, double kFront = 5, double kBack = 10,
                     double kSide = 5, double kTop = 5) {
  Domain d;

  d.xMin = x0 - kFront * Lx;
  d.xMax = x0 + Lx + kBack * Lx;

  d.yMin = y0;
  d.yMax = y0 + Ly + kSide * Ly;

  d.zMin = z0;
  d.zMax = z0 + Lz + kTop * Lz;

  return d;
}

scalar computeSurfaceAreas
(
    const triSurface& surface,
    scalarField& regionAreas
)
{
    regionAreas.setSize(surface.patches().size(), 0.0);
    scalar totalArea = 0.0;
    forAll(surface, facei) {
        const labelledTri& tri = surface[facei];

        const point& a = surface.points()[tri[0]];
        const point& b = surface.points()[tri[1]];
        const point& c = surface.points()[tri[2]];

        const scalar triangleArea = 0.5 * mag((b - a) ^ (c - a));
        totalArea += triangleArea;

        const label region = tri.region();
        if (region >= 0 && region < surface.patches().size()) {
            regionAreas[region] += triangleArea;
        }
    }

    return totalArea;
}

int main(int argc, char *argv[]) {
  argList::noParallel(); // Avoid parallelisation
  argList::validArgs.append(
      "stlFile"); // Add the expected argument for the STL file
  argList::validArgs.append("targetSize");
  argList::validArgs.append("surfaceRefinementLevel");
  argList::validArgs.append("regionRefinementLevel");
  argList args(argc,
               argv); // Create an argument list from the command line arguments
  
  if (argc != 5) {
    FatalErrorIn(args.executable())
        << "Wrong number of arguments. Expected: " << args.executable()
        << " <stlFile> <targetSize> <surfaceRefinementLevel>"
        << " <regionRefinementLevel>" << nl << "Usage: "
        << args.executable()
        << " <stlFile> <targetSize> <surfaceRefinementLevel>"
        << " <regionRefinementLevel>" << exit(FatalError);
  }

  Info << "Reading STL file: " << args[1] << nl << endl;
  // Correct class for loading STL files natively
  triSurface surface(args[1]);

  scalarField regionAreas;
  const scalar totalSurfaceArea = computeSurfaceAreas(surface, regionAreas);
  if (totalSurfaceArea <= 0 || surface.patches().size() == 0) {
    FatalErrorIn(args.executable())
        << "The STL must contain at least one non-empty named region"
        << exit(FatalError);
  }

  OFstream regionAreaOs("system/meshRegionAreas");
  OFstream geometryRegionOs("system/meshGeometryRegions");
  OFstream layerRegionOs("system/meshLayerRegions");
  label activeRegions = 0;
  std::cout << "STL surface area: " << totalSurfaceArea << nl;
  forAll(surface.patches(), regioni) {
    const scalar regionArea = regionAreas[regioni];
    if (regionArea <= 0) {
      continue;
    }

    const word& regionName = surface.patches()[regioni].name();
    ++activeRegions;
    std::cout << "Region " << regionName << " surface area: "
              << regionArea << nl;

    regionAreaOs << regionName << " " << regionArea << nl;
    geometryRegionOs << regionName << nl
                     << "{" << nl
                     << "    name " << regionName << ";" << nl
                     << "}" << nl;
    layerRegionOs << regionName << nl
                  << "{" << nl
                  << "    nSurfaceLayers $nSurfaceLayers;" << nl
                  << "}" << nl;
  }
  if (activeRegions == 0) {
    FatalErrorIn(args.executable())
        << "The STL contains no named regions with positive surface area"
        << exit(FatalError);
  }

  const scalar targetSize = std::stod(args[2]);
  if (targetSize <= 0) {
    FatalErrorIn(args.executable())
        << "Target size must be positive. Received targetSize = " << targetSize
        << exit(FatalError);
  }

  const scalar surfaceLevelInput = std::stod(args[3]);
  const scalar regionLevelInput = std::stod(args[4]);
  if (surfaceLevelInput < 0 || std::floor(surfaceLevelInput) != surfaceLevelInput ||
      regionLevelInput < 0 || std::floor(regionLevelInput) != regionLevelInput) {
    FatalErrorIn(args.executable())
        << "Surface and region refinement levels must be non-negative integers"
        << exit(FatalError);
  }
  const label surfaceLevel = static_cast<label>(surfaceLevelInput);
  const label regionLevel = static_cast<label>(regionLevelInput);

  // Calculate bounding box natively in memory
  boundBox bb(surface.points(), true);

  Domain d = computeDomain(bb.span().x(), bb.span().y(), bb.span().z(),
                           bb.min().x(), bb.min().y(), bb.min().z());

  double Lx = bb.span().x();
  double Ly = bb.span().y();
  double Lz = bb.span().z();

  std::cout << " stl dimensions are: " << Lx << "\t" << Ly << "\t" << Lz << "\n";

  // Compute final target cell counts from the requested background size.
  double xLength = d.xMax - d.xMin;
  double yLength = d.yMax - d.yMin;
  double zLength = d.zMax - d.zMin;
  const label xTargetCells = std::ceil(xLength / targetSize);
  const label yTargetCells = std::ceil(yLength / targetSize);
  const label zTargetCells = std::ceil(zLength / targetSize);

  // Keep the serial blockMesh seed bounded, then reach the requested size
  // through parallel global refinements. This is an internal workflow policy.
  constexpr std::int64_t maxSerialBlockMeshCells = 50000;
  label autoRefinementLevels = 0;
  std::int64_t refinementScale = 1;
  auto seedCellCount = [&](const std::int64_t scale) {
    const std::int64_t nx = (xTargetCells + scale - 1) / scale;
    const std::int64_t ny = (yTargetCells + scale - 1) / scale;
    const std::int64_t nz = (zTargetCells + scale - 1) / scale;
    return nx * ny * nz;
  };
  while (seedCellCount(refinementScale) > maxSerialBlockMeshCells) {
    if (autoRefinementLevels >= 30) {
      FatalErrorIn(args.executable())
          << "Could not reduce the serial blockMesh seed to the configured limit"
          << exit(FatalError);
    }
    ++autoRefinementLevels;
    refinementScale *= 2;
  }
  const label xNumCell = (xTargetCells + refinementScale - 1) / refinementScale;
  const label yNumCell = (yTargetCells + refinementScale - 1) / refinementScale;
  const label zNumCell = (zTargetCells + refinementScale - 1) / refinementScale;
  const label effectiveSurfaceLevel = surfaceLevel + autoRefinementLevels;
  const label effectiveRegionLevel = regionLevel + autoRefinementLevels;

  Info << "Automatic parallel background refinements: "
       << autoRefinementLevels << nl
       << "blockMesh seed cells: " << xNumCell << " x " << yNumCell
       << " x " << zNumCell << nl
       << "Effective snappy surface/region levels: " << effectiveSurfaceLevel
       << " / " << effectiveRegionLevel << nl << endl;

  // Compute an outside seed point that remains inside the computational domain.
  const double xOffset = std::max(2.5 * targetSize, 0.40 * Lx);
  const double yOffset = std::max(1.5 * targetSize, 0.25 * Ly);
  const double zOffset = std::max(2.0 * targetSize, 0.35 * Lz);

  const double locX = bb.min().x() - xOffset;
  const double locY = bb.max().y() + yOffset;
  const double locZ = bb.max().z() + zOffset;

  // =========================================================================
  // REFINEMENT BOX CALCULATION
  // =========================================================================

  // X: upstream margin (20% Lx) and extended downstream wake region (1.0 Lx)
  const double refBoxXMin = std::max(d.xMin, bb.min().x() - 0.20 * Lx);
  const double refBoxXMax = std::min(d.xMax, bb.max().x() + 1.0 * Lx);

  // Y: symmetric lateral expansion clamped to the computational domain
  // boundaries (natively respects symmetry planes)
  const double refBoxYMin = std::max(d.yMin, bb.min().y() - 0.30 * Ly);
  const double refBoxYMax = std::min(d.yMax, bb.max().y() + 0.30 * Ly);

  // Z: bounded from ground/road level up to 35% vehicle height above the roof
  const double refBoxZMin = std::max(d.zMin, bb.min().z());
  const double refBoxZMax = std::min(d.zMax, bb.max().z() + 0.35 * Lz);

  const scalar boundingBoxVolume = Lx * Ly * Lz;



  OFstream os("system/domainParams");
  os << "xMin " << d.xMin << ";" << nl << "xMax " << d.xMax << ";" << nl
     << "yMin " << d.yMin << ";" << nl << "yMax " << d.yMax << ";" << nl
     << "zMin " << d.zMin << ";" << nl << "zMax " << d.zMax << ";" << nl
     << "boundingBoxVolume " << boundingBoxVolume << ";" << nl
     << "nCells (" << xNumCell << " " << yNumCell << " " << zNumCell << ");"
     << endl;

  os << "domainVolume " << xLength * yLength * zLength << ";" << nl
     << "refinementBoxVolume "
     << (refBoxXMax - refBoxXMin) * (refBoxYMax - refBoxYMin) *
            (refBoxZMax - refBoxZMin)
     << ";" << nl
     << "surfaceArea " << totalSurfaceArea << ";" << nl
     << "backgroundCellSize " << targetSize << ";" << endl;

  OFstream derivedOs("system/meshDerivedParams");
  derivedOs << "// --- Automatically derived mesh refinement parameters ---" << nl
            << "autoRefinementLevels " << autoRefinementLevels << ";" << nl
            << "effectiveSurfaceRefinementLevel " << effectiveSurfaceLevel << ";" << nl
            << "effectiveRegionRefinementLevel " << effectiveRegionLevel << ";"
            << endl;

  os << "// --- snappyHexMesh seed point ---" << nl << "locInMeshX " << locX
     << ";" << nl << "locInMeshY " << locY << ";" << nl << "locInMeshZ " << locZ
     << ";" << endl;

  // Export refinementBox vector and scalar definitions for snappyHexMeshDict
  os << "// --- snappyHexMesh refinementBox ---" << nl << "refBoxMin ("
     << refBoxXMin << " " << refBoxYMin << " " << refBoxZMin << ");" << nl
     << "refBoxMax (" << refBoxXMax << " " << refBoxYMax << " " << refBoxZMax
     << ");" << nl << "refBoxXMin " << refBoxXMin << ";" << nl << "refBoxXMax "
     << refBoxXMax << ";" << nl << "refBoxYMin " << refBoxYMin << ";" << nl
     << "refBoxYMax " << refBoxYMax << ";" << nl << "refBoxZMin " << refBoxZMin
     << ";" << nl << "refBoxZMax " << refBoxZMax << ";" << endl;

  Info << "Writing domain parameters to system/domainParams" << nl << endl;
  Info << "\nEnd\n" << endl;
  
  return 0;
}
