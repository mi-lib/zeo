/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_voronoi3d - 3D Voronoi diagram.
 */

#ifndef __ZEO_VORONOI3D_H__
#define __ZEO_VORONOI3D_H__

#include <zeo/zeo_vec3d_data.h>

/* 3D Delaunay tetrahedralization */

/*! \struct zDelaunayTetra3D
 * \brief 3D tetrahedron class for Delaunay tetrahedralization.
 */
ZDEF_STRUCT( __ZEO_CLASS_EXPORT, zDelaunayTetra3D ){
  zTetra3D t;               /*!< tetrahedron, the orientation of which is positive */
  zDelaunayTetra3D *adj[4]; /*!< adjacent tetrahedra. adj[i] shares the i-th face, which is opposite to the i-th vertex, and is the null pointer if the face is on the convex hull. */
};
/*! \struct zDelaunayTetra3DList
 * \brief list of tetrahedra for Delaunay tetrahedralization.
 *
 * In C++, the destructor frees all cells of the list. A cell taken out by deleteHead(), deleteTail() or
 * purge() has to be freed by the caller.
 */
#ifdef __cplusplus
ZEDA_DEF_LIST_CLASS( _zDelaunayTetra3DList, zDelaunayTetra3DListCell, zDelaunayTetra3D );
struct zDelaunayTetra3DList : public _zDelaunayTetra3DList {
  ZEO_LIST_DEF_CLASS_METHOD( zDelaunayTetra3DList, zDelaunayTetra3DListCell )
  void fprint(FILE *fp = stdout) const;
};
#else
ZEDA_DEF_LIST_CLASS( zDelaunayTetra3DList, zDelaunayTetra3DListCell, zDelaunayTetra3D );
#endif /* __cplusplus */

__BEGIN_DECLS

#define zDelaunayTetra3DListDestroy( l ) zListDestroy( zDelaunayTetra3DListCell, l )

/*! \brief 3D Delaunay tetrahedralization
 *
 * zVec3DDataDelaunayTetrahedralize() finds the Delaunay tetrahedralization of a given set of 3D points \a data.
 * The result is stored as a list of tetrahedra zDelaunayTetra3D pointed by \a tl.
 * The tetrahedra exactly fill the convex hull of the points without a tolerance, so that some of them
 * might be arbitrarily thin (see zTetra3DIsDegenerate()), while the volume of none of them is zero.
 * If some points coincide with each other, only the first of them is used as a vertex.
 * If more than four points are on a sphere, the tetrahedralization is not unique. One of them is found.
 * \return
 * zVec3DDataDelaunayTetrahedralize() returns the true value if it succeeds. It returns the false value
 * and makes \a tl empty if the tetrahedralization does not exist, namely, if all points are coplanar,
 * collinear or coincide with each other, or if it fails to allocate memory.
 */
__ZEO_EXPORT bool zVec3DDataDelaunayTetrahedralize(zVec3DData *data, zDelaunayTetra3DList *tl);

/*! \brief print out edges of 3D tetrahedra of a list to the current position of a file (for debug) */
__ZEO_EXPORT void zDelaunayTetra3DListFPrint(FILE *fp, const zDelaunayTetra3DList *tl);

__END_DECLS

#ifdef __cplusplus
inline zDelaunayTetra3DList::~zDelaunayTetra3DList(){ this->destroy(); }
inline void zDelaunayTetra3DList::destroy(){ zDelaunayTetra3DListDestroy( this ); }
inline void zDelaunayTetra3DList::fprint(FILE *fp) const { zDelaunayTetra3DListFPrint( fp, this ); }

/* C++ aliases, which destroy the previous contents of the output */
namespace zeo {
inline bool delaunayTetrahedralize(zVec3DData *data, zDelaunayTetra3DList *tl){ zDelaunayTetra3DListDestroy( tl ); return zVec3DDataDelaunayTetrahedralize( data, tl ); }
} /* namespace zeo */
#endif /* __cplusplus */

#endif /* __ZEO_VORONOI3D_H__ */
