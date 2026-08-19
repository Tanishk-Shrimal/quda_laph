#include <hdf5.h>
#include <complex>
#include <string>
#include <vector>

class LaphHDF5Writer {
public:
    LaphHDF5Writer(const std::string& fname,
                   int Lt, int Lz, int Ly, int Lx, int Nc);
    ~LaphHDF5Writer();

    void write_level(int level, const std::complex<double>* data);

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

LaphHDF5Writer::~LaphHDF5Writer()
{
    H5Gclose(group_id);
    H5Fclose(file_id);
}

