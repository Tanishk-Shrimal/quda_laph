#include <hdf5.h>
#include <complex>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

class LaphHDF5Writer {
public:
    LaphHDF5Writer(const std::string& fname,
                   int Lt, int Lz, int Ly, int Lx, int Nc);
    ~LaphHDF5Writer();

    void write_level(int level, const std::complex<double>* data);

    // Eigenvalues of -Laplacian for every time slice and level: values[t*num_levels + level], real, in
    // lattice units, in the same level order as /eigenvectors/level_<n>.  Written to the dataset
    // /eigenvalues with shape (time, level).
    void write_eigenvalues(const std::vector<double>& values, int num_levels);

private:
    hid_t file_id;
    hid_t group_id;
    hsize_t dims[5];
};


LaphHDF5Writer::LaphHDF5Writer(const std::string& fname,
                               int Lt, int Lz, int Ly, int Lx, int Nc)
{
    file_id = H5Fcreate(fname.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    group_id = H5Gcreate(file_id, "/eigenvectors", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);

    dims[0] = Lt;
    dims[1] = Lz;
    dims[2] = Ly;
    dims[3] = Lx;
    dims[4] = Nc;
}

void LaphHDF5Writer::write_level(int level,
                                  const std::complex<double>* data)
{
    std::string dname = "level_" + std::to_string(level);

    hid_t space = H5Screate_simple(5, dims, nullptr);
    hid_t dtype = H5Tcreate(H5T_COMPOUND, sizeof(std::complex<double>));
    H5Tinsert(dtype, "r", 0, H5T_NATIVE_DOUBLE);
    H5Tinsert(dtype, "i", sizeof(double), H5T_NATIVE_DOUBLE);

    hid_t dset = H5Dcreate(group_id, dname.c_str(),
                           dtype, space, H5P_DEFAULT,
                           H5P_DEFAULT, H5P_DEFAULT);

    H5Dwrite(dset, dtype, H5S_ALL, H5S_ALL, H5P_DEFAULT, data);

    H5Dclose(dset);
    H5Sclose(space);
    H5Tclose(dtype);
}

void LaphHDF5Writer::write_eigenvalues(const std::vector<double>& values, int num_levels)
{
    hsize_t edims[2] = { dims[0], static_cast<hsize_t>(num_levels) };
    if (num_levels <= 0 || values.size() != edims[0]*edims[1])
        throw std::runtime_error("LaphHDF5Writer: wrong number of eigenvalues");

    hid_t space = H5Screate_simple(2, edims, nullptr);
    hid_t dset = H5Dcreate2(file_id, "/eigenvalues", H5T_NATIVE_DOUBLE, space,
                            H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    herr_t status = (dset < 0) ? -1
                  : H5Dwrite(dset, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, values.data());

    // say in the file what the numbers are
    const std::pair<const char*, std::string> attrs[] = {
        {"axes", "[\"time\", \"mode\"]"},
        {"description", "eigenvalues of minus the gauge-covariant 3d Laplacian (stout-smeared links), "
                        "lattice units, same mode order as the eigenvectors"} };
    for (const auto& a : attrs) {
        if (status < 0) break;
        hid_t stype = H5Tcopy(H5T_C_S1);
        H5Tset_size(stype, a.second.size());
        hid_t aspace = H5Screate(H5S_SCALAR);
        hid_t attr = H5Acreate2(dset, a.first, stype, aspace, H5P_DEFAULT, H5P_DEFAULT);
        status = (attr < 0) ? -1 : H5Awrite(attr, stype, a.second.data());
        if (attr >= 0) H5Aclose(attr);
        H5Sclose(aspace);
        H5Tclose(stype);
    }
    if (dset >= 0) H5Dclose(dset);
    H5Sclose(space);
    if (status < 0)
        throw std::runtime_error("LaphHDF5Writer: could not write /eigenvalues");
}

LaphHDF5Writer::~LaphHDF5Writer()
{
    H5Gclose(group_id);
    H5Fclose(file_id);
}

