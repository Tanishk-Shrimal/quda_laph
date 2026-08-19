#include "nrqcd_evolver.h"
#include "layout_info.h"
#include "laph_stdio.h"
#include "utils.h"
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstring>
#include <stdexcept>
#include <vector>

using namespace std;

namespace LaphEnv {
namespace {

using dcmplx = complex<double>;

struct NRQCDParams {
  double mass = 1.0;
  double u0 = 1.0;
  int stability = 2;
  bool symmetric = true;
  double c1 = 0.0;
  double c4 = 0.0;
  double c5 = 0.0;
  double c6 = 0.0;
};

int siteIndex(int x, int y, int z, int t, const vector<int>& n)
{
  return x + n[0] * (y + n[1] * (z + n[2] * t));
}

int wrap(int x, int n)
{
  x %= n;
  return (x < 0) ? x + n : x;
}

int spinColorOffset(int site, int spin, int color)
{
  return (site * FieldNspin + spin) * FieldNcolor + color;
}

int gaugeOffset(int site, int row, int col)
{
  return (site * FieldNcolor + row) * FieldNcolor + col;
}

NRQCDParams getNRQCDParams(const QuarkActionInfo& qaction)
{
  if (!qaction.isNRQCD())
    errorLaph("getNRQCDParams called for a non-NRQCD action");

  const vector<double>& r = qaction.getRValues();
  const vector<int>& i = qaction.getIValues();
  NRQCDParams p;
  p.mass = r[1];
  p.u0 = r[2];
  p.c1 = r[3];
  p.c4 = r[4];
  p.c5 = r[5];
  p.c6 = r[6];
  p.stability = i[2];
  p.symmetric = (i[3] != 0);
  if (p.mass <= 0.0) errorLaph("NRQCD Mass must be positive");
  if (p.u0 <= 0.0) errorLaph("NRQCD u0 must be positive");
  if (p.stability < 1) errorLaph("NRQCD stability parameter n must be positive");
  if (std::abs(p.c4) > 0.0)
    errorLaph("CPU NRQCD perambulator prototype does not yet support c4 sigma.B term");
  return p;
}

void ensureDoubleColorSpinor(const LattField& field, const string& name)
{
  if (field.getFieldSiteType() != FieldSiteType::ColorSpinVector)
    errorLaph(name + " must be a ColorSpinVector field");
  if (field.bytesPerWord() != sizeof(dcmplx))
    errorLaph(name + " must use CPUPrecision=double in the CPU NRQCD prototype");
}

void ensureDoubleGauge(const vector<LattField>& gauge)
{
  if (gauge.size() != size_t(LayoutInfo::Ndim))
    errorLaph("NRQCD evolution requires four gauge directions");
  for (int mu = 0; mu < LayoutInfo::Ndim; ++mu) {
    if (gauge[mu].getFieldSiteType() != FieldSiteType::ColorMatrix)
      errorLaph("NRQCD gauge field must contain ColorMatrix links");
    if (gauge[mu].bytesPerWord() != sizeof(dcmplx))
      errorLaph("NRQCD gauge field must use CPUPrecision=double in the CPU prototype");
  }
}

void gaugeMatVec(dcmplx out[FieldNcolor], const dcmplx* gauge, const dcmplx in[FieldNcolor])
{
  for (int row = 0; row < FieldNcolor; ++row) {
    out[row] = dcmplx(0.0, 0.0);
    for (int col = 0; col < FieldNcolor; ++col)
      out[row] += gauge[row * FieldNcolor + col] * in[col];
  }
}

void gaugeAdjMatVec(dcmplx out[FieldNcolor], const dcmplx* gauge, const dcmplx in[FieldNcolor])
{
  for (int row = 0; row < FieldNcolor; ++row) {
    out[row] = dcmplx(0.0, 0.0);
    for (int col = 0; col < FieldNcolor; ++col)
      out[row] += conj(gauge[col * FieldNcolor + row]) * in[col];
  }
}

void zeroTimeSlice(vector<dcmplx>& field, int time, const vector<int>& n)
{
  for (int z = 0; z < n[2]; ++z)
  for (int y = 0; y < n[1]; ++y)
  for (int x = 0; x < n[0]; ++x) {
    const int site = siteIndex(x, y, z, time, n);
    for (int s = 0; s < FieldNspin; ++s)
    for (int c = 0; c < FieldNcolor; ++c)
      field[spinColorOffset(site, s, c)] = dcmplx(0.0, 0.0);
  }
}

void spatialLaplacian(vector<dcmplx>& lap,
                      const vector<dcmplx>& psi,
                      const vector<vector<dcmplx>>& gauge,
                      int time,
                      const vector<int>& n,
                      const NRQCDParams& p)
{
  zeroTimeSlice(lap, time, n);

  for (int z = 0; z < n[2]; ++z)
  for (int y = 0; y < n[1]; ++y)
  for (int x = 0; x < n[0]; ++x) {
    const int site = siteIndex(x, y, z, time, n);
    for (int s = 0; s < 2; ++s) {
      dcmplx accum[FieldNcolor];
      for (int c = 0; c < FieldNcolor; ++c)
        accum[c] = -2.0 * double(LayoutInfo::Ndim - 1) * psi[spinColorOffset(site, s, c)];

      for (int dir = 0; dir < 3; ++dir) {
        int xp = x, yp = y, zp = z;
        int xm = x, ym = y, zm = z;
        if (dir == 0) { xp = wrap(x + 1, n[0]); xm = wrap(x - 1, n[0]); }
        if (dir == 1) { yp = wrap(y + 1, n[1]); ym = wrap(y - 1, n[1]); }
        if (dir == 2) { zp = wrap(z + 1, n[2]); zm = wrap(z - 1, n[2]); }
        const int site_p = siteIndex(xp, yp, zp, time, n);
        const int site_m = siteIndex(xm, ym, zm, time, n);

        dcmplx vec_p[FieldNcolor], vec_m[FieldNcolor], tmp[FieldNcolor];
        for (int c = 0; c < FieldNcolor; ++c) {
          vec_p[c] = psi[spinColorOffset(site_p, s, c)];
          vec_m[c] = psi[spinColorOffset(site_m, s, c)];
        }

        gaugeMatVec(tmp, &gauge[dir][gaugeOffset(site, 0, 0)], vec_p);
        for (int c = 0; c < FieldNcolor; ++c)
          accum[c] += tmp[c] / p.u0;

        gaugeAdjMatVec(tmp, &gauge[dir][gaugeOffset(site_m, 0, 0)], vec_m);
        for (int c = 0; c < FieldNcolor; ++c)
          accum[c] += tmp[c] / p.u0;
      }

      for (int c = 0; c < FieldNcolor; ++c)
        lap[spinColorOffset(site, s, c)] = accum[c];
    }
  }
}

void spatialDeltaFourth(vector<dcmplx>& delta4,
                        const vector<dcmplx>& psi,
                        const vector<vector<dcmplx>>& gauge,
                        int time,
                        const vector<int>& n,
                        const NRQCDParams& p)
{
  zeroTimeSlice(delta4, time, n);
  vector<dcmplx> deriv(psi.size(), dcmplx(0.0, 0.0));
  vector<dcmplx> second(psi.size(), dcmplx(0.0, 0.0));

  for (int dir = 0; dir < 3; ++dir) {
    zeroTimeSlice(deriv, time, n);
    zeroTimeSlice(second, time, n);

    for (int z = 0; z < n[2]; ++z)
    for (int y = 0; y < n[1]; ++y)
    for (int x = 0; x < n[0]; ++x) {
      const int site = siteIndex(x, y, z, time, n);
      int xp = x, yp = y, zp = z;
      int xm = x, ym = y, zm = z;
      if (dir == 0) { xp = wrap(x + 1, n[0]); xm = wrap(x - 1, n[0]); }
      if (dir == 1) { yp = wrap(y + 1, n[1]); ym = wrap(y - 1, n[1]); }
      if (dir == 2) { zp = wrap(z + 1, n[2]); zm = wrap(z - 1, n[2]); }
      const int site_p = siteIndex(xp, yp, zp, time, n);
      const int site_m = siteIndex(xm, ym, zm, time, n);

      for (int s = 0; s < 2; ++s) {
        dcmplx accum[FieldNcolor], vec_p[FieldNcolor], vec_m[FieldNcolor], tmp[FieldNcolor];
        for (int c = 0; c < FieldNcolor; ++c) {
          accum[c] = -2.0 * psi[spinColorOffset(site, s, c)];
          vec_p[c] = psi[spinColorOffset(site_p, s, c)];
          vec_m[c] = psi[spinColorOffset(site_m, s, c)];
        }
        gaugeMatVec(tmp, &gauge[dir][gaugeOffset(site, 0, 0)], vec_p);
        for (int c = 0; c < FieldNcolor; ++c) accum[c] += tmp[c] / p.u0;
        gaugeAdjMatVec(tmp, &gauge[dir][gaugeOffset(site_m, 0, 0)], vec_m);
        for (int c = 0; c < FieldNcolor; ++c) accum[c] += tmp[c] / p.u0;
        for (int c = 0; c < FieldNcolor; ++c) deriv[spinColorOffset(site, s, c)] = accum[c];
      }
    }

    // Apply the same one-direction second derivative to deriv.
    for (int z = 0; z < n[2]; ++z)
    for (int y = 0; y < n[1]; ++y)
    for (int x = 0; x < n[0]; ++x) {
      const int site = siteIndex(x, y, z, time, n);
      int xp = x, yp = y, zp = z;
      int xm = x, ym = y, zm = z;
      if (dir == 0) { xp = wrap(x + 1, n[0]); xm = wrap(x - 1, n[0]); }
      if (dir == 1) { yp = wrap(y + 1, n[1]); ym = wrap(y - 1, n[1]); }
      if (dir == 2) { zp = wrap(z + 1, n[2]); zm = wrap(z - 1, n[2]); }
      const int site_p = siteIndex(xp, yp, zp, time, n);
      const int site_m = siteIndex(xm, ym, zm, time, n);

      for (int s = 0; s < 2; ++s) {
        dcmplx accum[FieldNcolor], vec_p[FieldNcolor], vec_m[FieldNcolor], tmp[FieldNcolor];
        for (int c = 0; c < FieldNcolor; ++c) {
          accum[c] = -2.0 * deriv[spinColorOffset(site, s, c)];
          vec_p[c] = deriv[spinColorOffset(site_p, s, c)];
          vec_m[c] = deriv[spinColorOffset(site_m, s, c)];
        }
        gaugeMatVec(tmp, &gauge[dir][gaugeOffset(site, 0, 0)], vec_p);
        for (int c = 0; c < FieldNcolor; ++c) accum[c] += tmp[c] / p.u0;
        gaugeAdjMatVec(tmp, &gauge[dir][gaugeOffset(site_m, 0, 0)], vec_m);
        for (int c = 0; c < FieldNcolor; ++c) accum[c] += tmp[c] / p.u0;
        for (int c = 0; c < FieldNcolor; ++c) second[spinColorOffset(site, s, c)] = accum[c];
      }
    }

    for (int z = 0; z < n[2]; ++z)
    for (int y = 0; y < n[1]; ++y)
    for (int x = 0; x < n[0]; ++x) {
      const int site = siteIndex(x, y, z, time, n);
      for (int s = 0; s < 2; ++s)
      for (int c = 0; c < FieldNcolor; ++c)
        delta4[spinColorOffset(site, s, c)] += second[spinColorOffset(site, s, c)];
    }
  }
}

void applyKinetic(vector<dcmplx>& psi,
                  vector<dcmplx>& lap,
                  const vector<vector<dcmplx>>& gauge,
                  int time,
                  const vector<int>& n,
                  const NRQCDParams& p)
{
  const double denom = p.symmetric ? double(2 * p.stability) : double(p.stability);
  const double inv_stability = 1.0 / denom;
  for (int iter = 0; iter < p.stability; ++iter) {
    spatialLaplacian(lap, psi, gauge, time, n, p);
    for (int z = 0; z < n[2]; ++z)
    for (int y = 0; y < n[1]; ++y)
    for (int x = 0; x < n[0]; ++x) {
      const int site = siteIndex(x, y, z, time, n);
      for (int s = 0; s < 2; ++s)
      for (int c = 0; c < FieldNcolor; ++c) {
        const int off = spinColorOffset(site, s, c);
        const dcmplx h0 = -lap[off] / (2.0 * p.mass);
        psi[off] -= inv_stability * h0;
      }
    }
  }
}

void applyDeltaH(vector<dcmplx>& psi,
                 vector<dcmplx>& lap,
                 vector<dcmplx>& work,
                 const vector<vector<dcmplx>>& gauge,
                 int time,
                 const vector<int>& n,
                 const NRQCDParams& p)
{
  if (p.c1 == 0.0 && p.c5 == 0.0 && p.c6 == 0.0)
    return;

  vector<dcmplx> correction(psi.size(), dcmplx(0.0, 0.0));
  if (p.c1 != 0.0 || p.c6 != 0.0) {
    spatialLaplacian(lap, psi, gauge, time, n, p);
    spatialLaplacian(work, lap, gauge, time, n, p);
    const double mass2 = p.mass * p.mass;
    const double mass3 = mass2 * p.mass;
    const double coeff = -p.c1 / (8.0 * mass3) - p.c6 / (16.0 * double(p.stability) * mass2);
    for (int z = 0; z < n[2]; ++z)
    for (int y = 0; y < n[1]; ++y)
    for (int x = 0; x < n[0]; ++x) {
      const int site = siteIndex(x, y, z, time, n);
      for (int s = 0; s < 2; ++s)
      for (int c = 0; c < FieldNcolor; ++c)
        correction[spinColorOffset(site, s, c)] += coeff * work[spinColorOffset(site, s, c)];
    }
  }

  if (p.c5 != 0.0) {
    spatialDeltaFourth(work, psi, gauge, time, n, p);
    const double coeff = p.c5 / (24.0 * p.mass);
    for (int z = 0; z < n[2]; ++z)
    for (int y = 0; y < n[1]; ++y)
    for (int x = 0; x < n[0]; ++x) {
      const int site = siteIndex(x, y, z, time, n);
      for (int s = 0; s < 2; ++s)
      for (int c = 0; c < FieldNcolor; ++c)
        correction[spinColorOffset(site, s, c)] += coeff * work[spinColorOffset(site, s, c)];
    }
  }

  for (int z = 0; z < n[2]; ++z)
  for (int y = 0; y < n[1]; ++y)
  for (int x = 0; x < n[0]; ++x) {
    const int site = siteIndex(x, y, z, time, n);
    for (int s = 0; s < 2; ++s)
    for (int c = 0; c < FieldNcolor; ++c)
      psi[spinColorOffset(site, s, c)] -= correction[spinColorOffset(site, s, c)];
  }
}

void timeTransport(vector<dcmplx>& next,
                   const vector<dcmplx>& current,
                   const vector<vector<dcmplx>>& gauge,
                   int time,
                   int next_time,
                   const vector<int>& n,
                   const NRQCDParams& p)
{
  zeroTimeSlice(next, next_time, n);
  for (int z = 0; z < n[2]; ++z)
  for (int y = 0; y < n[1]; ++y)
  for (int x = 0; x < n[0]; ++x) {
    const int site = siteIndex(x, y, z, time, n);
    const int next_site = siteIndex(x, y, z, next_time, n);
    for (int s = 0; s < 2; ++s) {
      dcmplx vec[FieldNcolor], tmp[FieldNcolor];
      for (int c = 0; c < FieldNcolor; ++c)
        vec[c] = current[spinColorOffset(site, s, c)];
      gaugeAdjMatVec(tmp, &gauge[3][gaugeOffset(site, 0, 0)], vec);
      for (int c = 0; c < FieldNcolor; ++c)
        next[spinColorOffset(next_site, s, c)] = tmp[c] / p.u0;
    }
  }
}

void copyTimeSlice(vector<dcmplx>& dest,
                   const vector<dcmplx>& src,
                   int time,
                   const vector<int>& n)
{
  for (int z = 0; z < n[2]; ++z)
  for (int y = 0; y < n[1]; ++y)
  for (int x = 0; x < n[0]; ++x) {
    const int site = siteIndex(x, y, z, time, n);
    for (int s = 0; s < FieldNspin; ++s)
    for (int c = 0; c < FieldNcolor; ++c)
      dest[spinColorOffset(site, s, c)] = src[spinColorOffset(site, s, c)];
  }
}

} // namespace

void evolveNRQCDReference(LattField& prop,
                          const LattField& source,
                          const vector<LattField>& gauge,
                          const QuarkActionInfo& qaction,
                          int source_time)
{
  if (LayoutInfo::getNumRanks() != 1)
    errorLaph("CPU NRQCD perambulator prototype currently supports only one MPI rank");

  ensureDoubleColorSpinor(source, "NRQCD source");
  ensureDoubleGauge(gauge);

  const NRQCDParams p = getNRQCDParams(qaction);
  const vector<int>& n = LayoutInfo::getLattExtents();
  const int volume = LayoutInfo::getLatticeNumSites();
  const int nt = n[3];
  source_time = wrap(source_time, nt);

  prop.reset(FieldSiteType::ColorSpinVector);

  vector<dcmplx> src_lex(volume * FieldNspin * FieldNcolor);
  vector<dcmplx> prop_lex(volume * FieldNspin * FieldNcolor, dcmplx(0.0, 0.0));
  LayoutInfo::evenodd_to_lexico(reinterpret_cast<char*>(src_lex.data()),
                                source.getDataConstPtr(), source.bytesPerSite());

  vector<vector<dcmplx>> gauge_lex(LayoutInfo::Ndim);
  for (int mu = 0; mu < LayoutInfo::Ndim; ++mu) {
    gauge_lex[mu].resize(volume * FieldNcolor * FieldNcolor);
    LayoutInfo::evenodd_to_lexico(reinterpret_cast<char*>(gauge_lex[mu].data()),
                                  gauge[mu].getDataConstPtr(), gauge[mu].bytesPerSite());
  }

  vector<dcmplx> current(volume * FieldNspin * FieldNcolor, dcmplx(0.0, 0.0));
  vector<dcmplx> next(volume * FieldNspin * FieldNcolor, dcmplx(0.0, 0.0));
  vector<dcmplx> lap(volume * FieldNspin * FieldNcolor, dcmplx(0.0, 0.0));
  vector<dcmplx> work(volume * FieldNspin * FieldNcolor, dcmplx(0.0, 0.0));

  copyTimeSlice(current, src_lex, source_time, n);
  copyTimeSlice(prop_lex, current, source_time, n);

  for (int step = 0; step < nt - 1; ++step) {
    const int time = wrap(source_time + step, nt);
    const int next_time = wrap(time + 1, nt);

    applyKinetic(current, lap, gauge_lex, time, n, p);
    applyDeltaH(current, lap, work, gauge_lex, time, n, p);
    timeTransport(next, current, gauge_lex, time, next_time, n, p);
    if (p.symmetric)
      applyKinetic(next, lap, gauge_lex, next_time, n, p);

    copyTimeSlice(prop_lex, next, next_time, n);
    zeroTimeSlice(current, time, n);
    std::swap(current, next);
  }

  LayoutInfo::lexico_to_evenodd(prop.getDataPtr(),
                                reinterpret_cast<const char*>(prop_lex.data()),
                                prop.bytesPerSite());
}

void evolveNRQCDQudaMultiSrc(vector<LattField>& props,
                             const vector<LattField>& sources,
                             int num_src,
                             const QuarkActionInfo& qaction,
                             int source_time,
                             QudaInvertParam& invert_param)
{
  if (!qaction.isNRQCD())
    errorLaph("evolveNRQCDQudaMultiSrc called for a non-NRQCD action");
  if (num_src <= 0) return;
  if (int(props.size()) < num_src || int(sources.size()) < num_src)
    errorLaph("props and sources sizes must be >= num_src in evolveNRQCDQudaMultiSrc");

  const vector<double>& r = qaction.getRValues();
  const vector<int>& i = qaction.getIValues();
  if (r.size() < 7 || i.size() < 4)
    errorLaph("NRQCD action parameters are incomplete");

  vector<void*> hp_out(num_src);
  vector<void*> hp_source(num_src);

  for (int s = 0; s < num_src; ++s) {
    if (sources[s].getFieldSiteType() != FieldSiteType::ColorSpinVector)
      errorLaph("NRQCD source must be a ColorSpinVector field");
    props[s].reset(FieldSiteType::ColorSpinVector);
    hp_out[s] = props[s].getDataPtr();
    hp_source[s] = const_cast<char*>(sources[s].getDataConstPtr());
  }

  QudaNRQCDParam param = newQudaNRQCDParam();
  param.mass = r[1];
  param.u0 = r[2];
  param.c1 = r[3];
  param.c4 = r[4];
  param.c5 = r[5];
  param.c6 = r[6];
  param.stability = i[2];
  param.symmetric = i[3];
  param.t_dir = 3;
  param.source_time = source_time;

  QudaInvertParam inv_param_copy = invert_param;
  inv_param_copy.num_src = num_src;

  nrqcdPropagatorMultiSrcQuda(hp_out.data(), hp_source.data(), &param, &inv_param_copy);
}

void evolveNRQCDQuda(LattField& prop,
                     const LattField& source,
                     const QuarkActionInfo& qaction,
                     int source_time,
                     QudaInvertParam& invert_param)
{
  vector<LattField> props(1, FieldSiteType::ColorSpinVector);
  vector<LattField> sources(1, FieldSiteType::ColorSpinVector);
  sources[0] = source;
  evolveNRQCDQudaMultiSrc(props, sources, 1, qaction, source_time, invert_param);
  prop = std::move(props[0]);
}

} // namespace LaphEnv
