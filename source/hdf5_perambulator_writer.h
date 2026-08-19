#pragma once
#include <hdf5.h>
#include <complex>
#include <string>
#include <vector>
#include <stdexcept>
#include <sys/stat.h>
#include <sstream>
#include <iostream>

namespace LaphEnv {

/**
 * Memory-efficient, chunked and compressed HDF5 Writer for Perambulators.
 * Layout matches chroma_laph's fast block format:
 *   /perambulators/src_t_<t0>/data  [Nt, Nspin_src, Nspin_sink, Neigs_src, Neigs_sink]
 */
class PerambulatorHDF5Writer {
public:
    PerambulatorHDF5Writer(const std::string& fname,
                           int Nt_, int Nspin_, int Neigs_src_, int Neigs_sink_ = -1,
                           int compression_level = 4)
        : Nt(Nt_), Nspin(Nspin_), Neigs_src(Neigs_src_),
          Neigs_sink(Neigs_sink_ > 0 ? Neigs_sink_ : Neigs_src_),
          clevel(compression_level), file(-1), complex_type(-1)
    {
        struct stat st;
        bool exists = (stat(fname.c_str(), &st) == 0);

        if (exists) {
            file = H5Fopen(fname.c_str(), H5F_ACC_RDWR, H5P_DEFAULT);
        } else {
            file = H5Fcreate(fname.c_str(), H5F_ACC_EXCL, H5P_DEFAULT, H5P_DEFAULT);
        }

        if (file < 0) {
            throw std::runtime_error(std::string("Failed to open/create HDF5 file: ") + fname);
        }

        // Standard complex compound type matching chroma_laph {"r", "i"}
        complex_type = H5Tcreate(H5T_COMPOUND, sizeof(std::complex<double>));
        H5Tinsert(complex_type, "r", 0, H5T_NATIVE_DOUBLE);
        H5Tinsert(complex_type, "i", sizeof(double), H5T_NATIVE_DOUBLE);

        ensure_group("/perambulators");

        // Write metadata attributes to /perambulators
        hid_t grp = H5Gopen2(file, "/perambulators", H5P_DEFAULT);
        if (grp >= 0) {
            write_str_attr(grp, "format", "LAPH_5D_PERAMBULATOR");
            write_str_attr(grp, "dimension_order", "t_sink, spin_src, spin_sink, src_eigs, snk_eigs");
            write_str_attr(grp, "dim_0", "t_sink");
            write_str_attr(grp, "dim_1", "spin_src");
            write_str_attr(grp, "dim_2", "spin_sink");
            write_str_attr(grp, "dim_3", "src_eigs");
            write_str_attr(grp, "dim_4", "snk_eigs");
            write_int_attr(grp, "Nt", Nt);
            write_int_attr(grp, "Nspin_src", Nspin);
            write_int_attr(grp, "Nspin_sink", Nspin);
            write_int_attr(grp, "Neigs_src", Neigs_src);
            write_int_attr(grp, "Neigs_sink", Neigs_sink);
            write_str_attr(grp, "created_by", "QUDA_LAPH");
            H5Gclose(grp);
        }
    }

    ~PerambulatorHDF5Writer() {
        if (complex_type >= 0) H5Tclose(complex_type);
        if (file >= 0) H5Fclose(file);
    }

    // Ensures the 5D dataset /perambulators/src_t_%d/data exists with chunking + compression
    void ensure_dataset(int src_time) {
        std::ostringstream oss;
        oss << "/perambulators/src_t_" << src_time;
        std::string grp_name = oss.str();
        ensure_group(grp_name.c_str());

        std::string dset_path = grp_name + "/data";
        if (H5Lexists(file, dset_path.c_str(), H5P_DEFAULT) > 0) {
            return; // already created
        }

        // 5D dimensions: [Nt, Nspin_src, Nspin_sink, Neigs_src, Neigs_sink]
        hsize_t dims[5] = {
            static_cast<hsize_t>(Nt),
            static_cast<hsize_t>(Nspin),
            static_cast<hsize_t>(Nspin),
            static_cast<hsize_t>(Neigs_src),
            static_cast<hsize_t>(Neigs_sink)
        };

        // Chunking: [1, 1, Nspin, 1, Neigs_sink]
        hsize_t chunk[5] = {
            1,
            1,
            static_cast<hsize_t>(Nspin),
            1,
            static_cast<hsize_t>(Neigs_sink)
        };

        hid_t space = H5Screate_simple(5, dims, nullptr);
        hid_t dcpl = H5Pcreate(H5P_DATASET_CREATE);
        H5Pset_chunk(dcpl, 5, chunk);

        if (clevel > 0) {
            H5Pset_deflate(dcpl, clevel);
        }

        hid_t dset = H5Dcreate2(file, dset_path.c_str(), complex_type, space,
                                H5P_DEFAULT, dcpl, H5P_DEFAULT);

        if (dset >= 0) {
            write_str_attr(dset, "dimension_order", "t_sink, spin_src, spin_sink, src_eigs, snk_eigs");
            write_str_attr(dset, "shape_description", "[Nt, Nspin_src, Nspin_sink, Neigs_src, Neigs_sink]");
            write_int_attr(dset, "src_t", src_time);
            write_int_attr(dset, "Nt", Nt);
            write_int_attr(dset, "Nspin_src", Nspin);
            write_int_attr(dset, "Nspin_sink", Nspin);
            write_int_attr(dset, "Neigs_src", Neigs_src);
            write_int_attr(dset, "Neigs_sink", Neigs_sink);
            H5Dclose(dset);
        }
        H5Pclose(dcpl);
        H5Sclose(space);
    }

    // Write a hyperslab corresponding to a single sink time, source spin, sink spin, source ev
    void write_record(int src_time, int src_spin_1based,
                      int sink_time, int sink_spin_0based,
                      int src_ev,
                      const std::complex<double>* data)
    {
        ensure_dataset(src_time);

        std::ostringstream oss;
        oss << "/perambulators/src_t_" << src_time << "/data";
        std::string dset_path = oss.str();

        hid_t dset = H5Dopen2(file, dset_path.c_str(), H5P_DEFAULT);
        if (dset < 0) {
            throw std::runtime_error(std::string("Failed to open dataset: ") + dset_path);
        }

        int src_spin_0based = src_spin_1based - 1;

        hsize_t start[5] = {
            static_cast<hsize_t>(sink_time),
            static_cast<hsize_t>(src_spin_0based),
            static_cast<hsize_t>(sink_spin_0based),
            static_cast<hsize_t>(src_ev),
            0
        };
        hsize_t count[5] = { 1, 1, 1, 1, static_cast<hsize_t>(Neigs_sink) };

        hid_t filespace = H5Dget_space(dset);
        H5Sselect_hyperslab(filespace, H5S_SELECT_SET, start, nullptr, count, nullptr);

        hsize_t mem_dims[1] = { static_cast<hsize_t>(Neigs_sink) };
        hid_t memspace = H5Screate_simple(1, mem_dims, nullptr);

        H5Dwrite(dset, complex_type, memspace, filespace, H5P_DEFAULT, data);

        H5Sclose(memspace);
        H5Sclose(filespace);
        H5Dclose(dset);
    }

    void create_src_block(int src_time, int src_spin) {
        ensure_dataset(src_time);
    }

private:
    int Nt, Nspin, Neigs_src, Neigs_sink, clevel;
    hid_t file, complex_type;

    void ensure_group(const char* path) {
        if (H5Lexists(file, path, H5P_DEFAULT) <= 0) {
            hid_t g = H5Gcreate2(file, path, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
            if (g >= 0) H5Gclose(g);
        }
    }

    static void write_str_attr(hid_t loc, const std::string& name, const std::string& val) {
        if (H5Aexists(loc, name.c_str()) > 0) {
            H5Adelete(loc, name.c_str());
        }
        hid_t str_type = H5Tcopy(H5T_C_S1);
        H5Tset_size(str_type, val.length() + 1);
        H5Tset_strpad(str_type, H5T_STR_NULLTERM);
        hid_t space = H5Screate(H5S_SCALAR);
        hid_t attr = H5Acreate2(loc, name.c_str(), str_type, space, H5P_DEFAULT, H5P_DEFAULT);
        if (attr >= 0) {
            H5Awrite(attr, str_type, val.c_str());
            H5Aclose(attr);
        }
        H5Sclose(space);
        H5Tclose(str_type);
    }

    static void write_int_attr(hid_t loc, const std::string& name, int val) {
        if (H5Aexists(loc, name.c_str()) > 0) {
            H5Adelete(loc, name.c_str());
        }
        hid_t space = H5Screate(H5S_SCALAR);
        hid_t attr = H5Acreate2(loc, name.c_str(), H5T_NATIVE_INT, space, H5P_DEFAULT, H5P_DEFAULT);
        if (attr >= 0) {
            H5Awrite(attr, H5T_NATIVE_INT, &val);
            H5Aclose(attr);
        }
        H5Sclose(space);
    }
};

/**
 * Fast hyperslab HDF5 Reader for Perambulators.
 */
class PerambulatorHDF5Reader {
public:
    PerambulatorHDF5Reader(const std::string& fname)
        : file(-1), complex_type(-1)
    {
        file = H5Fopen(fname.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
        if (file < 0) {
            throw std::runtime_error(std::string("Failed to open HDF5 file for reading: ") + fname);
        }

        complex_type = H5Tcreate(H5T_COMPOUND, sizeof(std::complex<double>));
        H5Tinsert(complex_type, "r", 0, H5T_NATIVE_DOUBLE);
        H5Tinsert(complex_type, "i", sizeof(double), H5T_NATIVE_DOUBLE);
    }

    ~PerambulatorHDF5Reader() {
        if (complex_type >= 0) H5Tclose(complex_type);
        if (file >= 0) H5Fclose(file);
    }

    void read_record(int src_time, int src_spin_1based,
                     int sink_time, int sink_spin_0based,
                     int src_ev, int neigs_sink,
                     std::complex<double>* data_out)
    {
        std::ostringstream oss;
        oss << "/perambulators/src_t_" << src_time << "/data";
        std::string dset_path = oss.str();

        hid_t dset = H5Dopen2(file, dset_path.c_str(), H5P_DEFAULT);
        if (dset < 0) {
            throw std::runtime_error(std::string("Failed to open dataset: ") + dset_path);
        }

        int src_spin_0based = src_spin_1based - 1;

        hsize_t start[5] = {
            static_cast<hsize_t>(sink_time),
            static_cast<hsize_t>(src_spin_0based),
            static_cast<hsize_t>(sink_spin_0based),
            static_cast<hsize_t>(src_ev),
            0
        };
        hsize_t count[5] = { 1, 1, 1, 1, static_cast<hsize_t>(neigs_sink) };

        hid_t filespace = H5Dget_space(dset);
        H5Sselect_hyperslab(filespace, H5S_SELECT_SET, start, nullptr, count, nullptr);

        hsize_t mem_dims[1] = { static_cast<hsize_t>(neigs_sink) };
        hid_t memspace = H5Screate_simple(1, mem_dims, nullptr);

        H5Dread(dset, complex_type, memspace, filespace, H5P_DEFAULT, data_out);

        H5Sclose(memspace);
        H5Sclose(filespace);
        H5Dclose(dset);
    }

private:
    hid_t file, complex_type;
};

} // namespace LaphEnv
