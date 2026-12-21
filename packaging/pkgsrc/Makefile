# Copyright (C) 2026 Eric C. Brown

DISTNAME=	aim-1.0.0
DISTFILES=	v1.0.0.tar.gz
CATEGORIES=	science
MASTER_SITES=	https://github.com/ecbrown/aim/archive/refs/tags/
WRKSRC=		${WRKDIR}/aim-1.0.0

MAINTAINER=	pkgsrc-users@NetBSD.org
HOMEPAGE=	https://ericcbrown.com/aim/
COMMENT=	Atoms-in-Molecules topology and basin analysis library
LICENSE=	mit AND cc-by-v4.0
LICENSE_FILE=	${WRKSRC}/LICENSE

USE_LANGUAGES=	c
USE_TOOLS+=	makeinfo
INFO_FILES=	yes
PKGINFODIR=	info

CMAKE_CONFIGURE_ARGS+=	-DCMAKE_BUILD_TYPE=Release \
			-DCMAKE_INSTALL_INFODIR=info \
			-DCMAKE_INSTALL_MANDIR=${PKGMANDIR} \
			-DAIM_BLAS_INT=LP64 \
			-DAIM_ENABLE_HDF5=ON \
			-DAIM_ENABLE_MANUAL=OFF \
			-DAIM_ENABLE_OPENMP=OFF \
			-DAIM_USE_CCACHE=OFF \
			-DAIM_USE_SYSTEM_BLAS=ON

# The CLI pulls in aim; do not build the default test executable set.
BUILD_TARGET=	aim_cli aim_static aim_hosted_bundle

.include "../../devel/cmake/build.mk"
.include "../../devel/hdf5/buildlink3.mk"
.include "../../math/openblas/buildlink3.mk"
.include "../../mk/bsd.pkg.mk"
