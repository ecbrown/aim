# Copyright (C) 2026 Eric C. Brown

PORTNAME=	aim
DISTVERSION=	1.0.0
CATEGORIES=	science
MASTER_SITES=	https://github.com/ecbrown/aim/archive/refs/tags/
DISTFILES=	v${DISTVERSION}.tar.gz
DIST_SUBDIR=	${PORTNAME}-${DISTVERSION}
WRKSRC=		${WRKDIR}/${PORTNAME}-${DISTVERSION}

MAINTAINER=	ports@FreeBSD.org
COMMENT=	Atoms-in-Molecules topology and basin analysis library
WWW=		https://ericcbrown.com/aim/

LICENSE=	MIT CC-BY-4.0
LICENSE_COMB=	multi
LICENSE_FILE_MIT=	${WRKSRC}/LICENSE
LICENSE_FILE_CC-BY-4.0=	${WRKSRC}/LICENSE-CONTENT.md

LIB_DEPENDS=	libhdf5.so:science/hdf5 \
		libopenblas.so:math/openblas

USES=		cmake texinfo
CMAKE_BUILD_TYPE=	Release
INFO=		aim
INFO_PATH=	info
MAN1=		aim.1
MAN3=		aim.3
CMAKE_ON=	AIM_ENABLE_HDF5 AIM_USE_SYSTEM_BLAS
CMAKE_OFF=	AIM_ENABLE_MANUAL AIM_ENABLE_OPENMP
CMAKE_ARGS+=	-DAIM_BLAS_INT:STRING=LP64 \
		-DCMAKE_INSTALL_INFODIR:PATH=info \
		-DCMAKE_INSTALL_MANDIR:PATH=share/man \
		-DAIM_USE_CCACHE:BOOL=OFF

# The CLI depends on aim; list only package artifacts, not the default test set.
ALL_TARGET=	aim_cli aim_static aim_hosted_bundle

.include <bsd.port.mk>
