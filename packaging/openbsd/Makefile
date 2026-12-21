# Copyright (C) 2026 Eric C. Brown

COMMENT =	Atoms-in-Molecules topology and basin analysis library

V =		1.0.0
DISTNAME =	aim-${V}
DISTFILES =	v${V}.tar.gz
SITES =		https://github.com/ecbrown/aim/archive/refs/tags/
WRKDIST =	${WRKDIR}/aim-${V}

CATEGORIES =	science
HOMEPAGE =	https://ericcbrown.com/aim/

# The source code is MIT-licensed; the package uses the code license.
PERMIT_PACKAGE = Yes
PERMIT_DISTFILES = Yes

SHARED_LIBS +=	aim 1.0

WANTLIB +=	blas c hdf5 lapack m pthread
LIB_DEPENDS =	hdf5.8.0:science/hdf5 \
		blas.2.2:math/lapack \
		lapack.7.2:math/lapack

MODULES =	devel/cmake
BUILD_DEPENDS = texinfo-*:print/texinfo
MODCMAKE_DEBUG = No
CONFIGURE_ARGS += -DCMAKE_BUILD_TYPE=Release \
		-DCMAKE_INSTALL_INFODIR=info \
		-DCMAKE_INSTALL_MANDIR=man \
		-DAIM_BLAS_INT=LP64 \
		-DAIM_ENABLE_HDF5=ON \
		-DAIM_ENABLE_MANUAL=OFF \
		-DAIM_ENABLE_OPENMP=OFF \
		-DAIM_USE_CCACHE=OFF \
		-DAIM_USE_SYSTEM_BLAS=ON

# The CLI pulls in aim; omit the default set of test executables.
ALL_TARGET = aim_cli aim_static aim_hosted_bundle

.include <bsd.port.mk>
