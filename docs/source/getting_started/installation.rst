Installation
============

Download the `MassCCS <https://github.com/cces-cepid/massccs>`_ or clone the repository on your computer::

    git clone https://github.com/cces-cepid/massccs.git


Required Software
~~~~~~~~~~~~~~~~~

MassCCS depends on the following software:

* A C++17 compiler: GCC 9.3+ (tested up to GCC 16)
* CMake 3.13+ (tested up to 4.5)
* Python 3.7+ (optional, only for the tests)

On Ubuntu/Debian, you can simply run the following commands to install them with the package manager::

  sudo apt install g++
  sudo apt-get install cmake

Installing
~~~~~~~~~~
.. _label:

This software uses CMake 3.13+ as its build system generator. On your terminal, run the following commands to compile the source code::
    
    cd massccs
    mkdir build  # Create build directory    
    cd build    
    cmake ..     # Generate Makefiles
    make         # Compile the program

There are additional options than can be used to compile the code. To see them, just run cmake ``cmake -LH ..``

The main ones are:

* ``USE_OPENMP`` (default ``ON``): use several threads.
* ``USE_NATIVE`` (default ``ON``): optimize for the CPU of this machine. Use ``-DUSE_NATIVE=OFF`` to run the program on other machines.
* ``USE_FASTMATH`` (default ``ON``): fast-math optimizations.
* ``BUILD_TESTING`` (default ``ON``): build the tests, that run with ``ctest``.
* ``BUILD_DOCUMENTATION``: add the target ``docs``, that needs Doxygen.

To install the program in another directory::

    cmake -DCMAKE_INSTALL_PREFIX=/path/to/install ..
    make install
