"""
MASS-CCS 2.0
This image is used for development of MASS-CCS
(Collision Cross Section calculations by the trajectory method).

Contents:
  Ubuntu 26.04
  GCC 16 (g++, OpenMP)
  CMAKE 3.31.9
  TOOLS (git, ccache, wget, ninja-build, gdb)
  Python 3 (scipy)
"""
# pylint: disable=invalid-name, undefined-variable, used-before-assignment
# pylama: ignore=E0602
# add docstring to Dockerfile
Stage0 += comment(__doc__.strip(), reformat=False)

# Image recipe
Stage0 += comment('Set the ubuntu version to 26.04.')
Stage0 += baseimage(image='ubuntu:26.04')

Stage0 += comment('Install the required packages.')


# Tools
Stage0 += packages(
    apt=[
        'autoconf',
        'automake',
        'build-essential',
        'ca-certificates',
        'ccache',
        'graphviz',
        'doxygen',
        'gdb',
        'gfortran',
        'git',
        'git-lfs',
        'gnupg',
        'gzip',
        'libglib2.0-dev',
        'libssl-dev',
        'ninja-build',
        'openssh-client',
        'pdsh',
        'pkg-config',
        'wget',
        'vim',
        'libzfp-dev'
    ],
)

Stage0 += shell(commands=['git lfs install'])
Stage0 += shell(commands=['apt-get update'])
Stage0 += shell(commands=['apt install software-properties-common -y'])
Stage0 += shell(commands=['apt install python3-pip -y'])
Stage0 += shell(commands=['add-apt-repository -y ppa:ubuntu-toolchain-r/test'])
Stage0 += shell(commands=['apt-get -y install gcc-16 g++-16'])
Stage0 += shell(commands=['apt upgrade -y']) 
Stage0 += shell(commands=['update-alternatives --install /usr/bin/gcc gcc /usr/bin/gcc-16 110 --slave /usr/bin/g++ g++ /usr/bin/g++-16'])

# Pythondocker image 
python = python(python2=False, devel=True)
Stage0 += python

Stage0 += packages(
    apt=[
        # 'python3-distutils',
        # 'python3-psutil',
        'python-is-python3',
        'python3-scipy'
    ]
)

# CMAKE
Stage0 += cmake(eula=True, version='3.31.9')