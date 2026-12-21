/*!
 \file paper_conversions.cpp
 \brief Headless check of the three camera model conversions of
        "On camera model conversions" (Goichon, Caron, Vasseur, Kanehiro, ICRA 2024),
        Section IV-A, with the camera parameters given in the paper.

 Each case calls the libPeR conversion (prCameraModelConvert) and compares the
 converted parameters with the values printed in the paper. Tolerances are fixed
 in this file and were written before the first run.

 Residual files are written to the directory given by the PER_DEMO_OUT
 environment variable (default: current directory).
 */

#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <string>

#include <per/prCameraModelConvert.h>
#include <per/prFisheyeEquidistant.h>
#include <per/prOmni.h>
#include <per/prPerspective.h>
#include <per/prPolyCart.h>

#include <visp/vpMatrix.h>

namespace
{
int g_failures = 0;

std::string outPath(const std::string &name)
{
  const char *dir = std::getenv("PER_DEMO_OUT");
  std::string d = (dir != NULL && dir[0] != '\0') ? std::string(dir) : std::string(".");
  return d + "/" + name;
}

void checkRel(const std::string &label, double ours, double paper, double relTol)
{
  double rel = std::fabs(ours - paper) / std::fabs(paper);
  bool ok = rel <= relTol;
  if (!ok)
    g_failures++;
  std::cout << "[demo]   " << std::left << std::setw(10) << label << " ours = " << std::setw(14) << std::setprecision(7)
            << ours << " paper = " << std::setw(12) << paper << " rel.diff = " << std::setprecision(3) << 100.0 * rel
            << " % (tol " << 100.0 * relTol << " %) " << (ok ? "OK" : "FAIL") << std::endl;
}

void checkAbs(const std::string &label, double ours, double paper, double absTol)
{
  double d = std::fabs(ours - paper);
  bool ok = d <= absTol;
  if (!ok)
    g_failures++;
  std::cout << "[demo]   " << std::left << std::setw(10) << label << " ours = " << std::setw(14) << std::setprecision(7)
            << ours << " paper = " << std::setw(12) << paper << " abs.diff = " << std::setprecision(3) << d << " (tol "
            << absTol << ") " << (ok ? "OK" : "FAIL") << std::endl;
}

void checkMax(const std::string &label, double ours, double paper, double maxVal)
{
  bool ok = ours <= maxVal;
  if (!ok)
    g_failures++;
  std::cout << "[demo]   " << std::left << std::setw(10) << label << " ours = " << std::setw(14) << std::setprecision(5)
            << ours << " paper = " << std::setw(12) << paper << " (must be <= " << maxVal << ") " << (ok ? "OK" : "FAIL")
            << std::endl;
}
} // namespace

int main()
{
  std::cout << std::fixed;
  std::cout.unsetf(std::ios_base::floatfield);

  // ---------------------------------------------------------------------------
  // A) Sec. IV-A.1: equidistant fisheye -> Unified Central Model (UCM)
  //    Prophesee Gen3.1 (640x480, k = 15 um) + Fujinon FE185C086HA-1 (f = 2.7 mm, 185 deg)
  //    Paper: alpha_u = alpha_v ~ 499.4629, xi = 1.7841, mean residual 0.06 px over 184 angles
  // ---------------------------------------------------------------------------
  {
    std::cout << "[demo] A) Equidistant fisheye -> UCM (paper Sec. IV-A.1)" << std::endl;
    const double f = 2.7e-3, k = 15e-6, FoV = 185.0;
    prFisheyeEquidistant fe;
    prOmni omni;
    fe.init(f / k, f / k, 320.0, 240.0);
    vpMatrix abs_err;
    double residual = prCameraModelConvert::convert(fe, omni, FoV, &abs_err);
    vpMatrix::save(outPath("residuals_equidistant2ucm.txt"), abs_err);
    std::cout << "[demo]   input  equidistant: alpha = " << fe.getau() << " u0 = " << fe.getu0() << " v0 = " << fe.getv0()
              << std::endl;
    std::cout << "[demo]   output UCM: alpha_u = " << std::setprecision(8) << omni.getau() << " alpha_v = " << omni.getav()
              << " u0 = " << omni.getu0() << " v0 = " << omni.getv0() << " xi = " << omni.getXi()
              << " ; residual rows = " << abs_err.getRows() << std::endl;
    checkRel("alpha_u", omni.getau(), 499.4629, 0.005);
    checkRel("xi", omni.getXi(), 1.7841, 0.005);
    checkMax("residual", residual, 0.06, 0.1);
  }

  // ---------------------------------------------------------------------------
  // B) Sec. IV-A.2: UCM -> Cartesian polynomial (OCamCalib catadioptric images)
  //    UCM from MIXEDVISION: 259.889, 259.335, 514.168, 382.797, xi = 0.975, FoV ~180 deg
  //    Paper: a0 = 131.4600, a2 = -0.0018 (OCamCalib reference a0* = 131.0074, a2* = -0.0018)
  // ---------------------------------------------------------------------------
  {
    std::cout << "[demo] B) UCM -> Cartesian polynomial (paper Sec. IV-A.2)" << std::endl;
    prOmni omni;
    prPolyCart pc;
    omni.init(259.8888419, 259.3345743, 514.1675494, 382.7969728, 0.9751280249);
    vpMatrix abs_err;
    double residual = prCameraModelConvert::convert(omni, pc, 180.0, &abs_err);
    vpMatrix::save(outPath("residuals_ucm2polycart.txt"), abs_err);
    std::cout << "[demo]   output PolyCart: u0 = " << pc.getu0() << " v0 = " << pc.getv0() << " a0 = " << pc.geta0()
              << " a1 = " << pc.geta1() << " a2 = " << pc.geta2() << " a3 = " << pc.geta3() << " a4 = " << pc.geta4()
              << " ; mean residual = " << residual << std::endl;
    checkRel("a0", pc.geta0(), 131.4600, 0.005);
    checkAbs("a2", pc.geta2(), -0.0018, 0.00005);
    checkRel("a0 vs ref", pc.geta0(), 131.0074, 0.01);
  }

  // ---------------------------------------------------------------------------
  // C) Sec. IV-A.3 / Table II: rational polynomial -> Brown-Conrady (Azure Kinect color, 2048x1536, 90 deg)
  //    Paper "Converted": k1 = 0.112, k2 = -0.110, k3 = 5.145e-2, p1/p2 unchanged
  // ---------------------------------------------------------------------------
  {
    std::cout << "[demo] C) Rational polynomial -> Brown-Conrady (paper Sec. IV-A.3, Table II)" << std::endl;
    const double au = 967.548, av = 967.409, u0 = 1025.603, v0 = 777.720;
    const double k1 = 0.39919957518577576, k2 = -2.5894720554351807, k3 = 1.5280966758728027;
    const double p1 = -1.5258635812642751e-06, p2 = -0.000308827351545915;
    const double k4 = 0.27556535601615906, k5 = -2.4022183418273926, k6 = 1.4482877254486084;
    prPerspective in(au, av, u0, v0, k1, k2, k3, p1, p2, k4, k5, k6);
    prPerspective out(au, av, u0, v0, k1, k2, k3, p1, p2, k4, k5, k6);
    vpMatrix abs_err;
    double residual = prCameraModelConvert::convert_distortions(&in, &out, 90.0, &abs_err);
    vpMatrix::save(outPath("residuals_rational2brown.txt"), abs_err);
    std::cout << "[demo]   output: k1 = " << out.getk1() << " k2 = " << out.getk2() << " k3 = " << out.getk3()
              << " p1 = " << out.getk4() << " p2 = " << out.getk5() << " k4..k6 = " << out.getk6() << " " << out.getk7()
              << " " << out.getk8() << " ; mean residual = " << residual << " px" << std::endl;
    checkRel("k1", out.getk1(), 0.112, 0.05);
    checkRel("k2", out.getk2(), -0.110, 0.05);
    checkRel("k3", out.getk3(), 5.145e-2, 0.05);
    checkAbs("p1", out.getk4(), -1.526e-6, 1e-9);
    checkAbs("p2", out.getk5(), -3.088e-4, 1e-7);
  }

  std::cout << "[demo] RESULT: " << (g_failures == 0 ? "PASS" : "FAIL") << " (" << g_failures
            << " parameter check(s) outside tolerance)" << std::endl;
  return g_failures == 0 ? 0 : 1;
}
