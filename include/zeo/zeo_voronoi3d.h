/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_voronoi3d - 3D Voronoi diagram.
 */

#ifndef __ZEO_VORONOI3D_H__
#define __ZEO_VORONOI3D_H__

#include <zeo/zeo_ph3d.h>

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

/* 3D Voronoi diagram */

/*! \struct zVoronoi3DData
 * \brief 3D Voronoi cell class.
 */
ZDEF_STRUCT( __ZEO_CLASS_EXPORT, zVoronoi3DData ){
  zVec3D *seed; /*!< seed */
  zPH3D cell;   /*!< convex polyhedron of the cell */
};
/*! \struct zVoronoi3DList
 * \brief list of 3D Voronoi cells.
 *
 * In C++, the destructor frees all cells of the list and polyhedra of them.
 */
#ifdef __cplusplus
ZEDA_DEF_LIST_CLASS( _zVoronoi3DList, zVoronoi3DCell, zVoronoi3DData );
struct zVoronoi3DList : public _zVoronoi3DList {
  ZEO_LIST_DEF_CLASS_METHOD( zVoronoi3DList, zVoronoi3DCell )
  void fprint(FILE *fp = stdout) const;
};
#else
ZEDA_DEF_LIST_CLASS( zVoronoi3DList, zVoronoi3DCell, zVoronoi3DData );
#endif /* __cplusplus */

__BEGIN_DECLS

/*! \brief destroy a list of 3D Voronoi cells */
__ZEO_EXPORT void zVoronoi3DListDestroy(zVoronoi3DList *vl);

/*! \brief 3D Voronoi diagram.
 *
 * zVec3DDataVoronoiDiagram() finds the Voronoi diagram of a given set of 3D points \a data.
 * The result is stored as a list of Voronoi cells zVoronoi3DCell pointed by \a vl. Each cell has a
 * pointer to the original point in \a data as the seed, so that \a data has to be kept while \a vl is used.
 * The cells are cut by the axis-aligned bounding box of the points enlarged by a half of the length of
 * its diagonal line in every direction, so that all of them are closed convex polyhedra and exactly
 * fill the box. Each polygonal face of a cell is divided into triangles.
 * If some points coincide with each other, only the first of them has a cell. A point does not have a
 * cell, either, if the cell is thinner than about zTOL times the length of the diagonal line of the box,
 * which happens only when the point is as close as that to other points on both sides.
 * \return
 * zVec3DDataVoronoiDiagram() returns the true value if it succeeds. It returns the false value and
 * makes \a vl empty if all points are coplanar, collinear or coincide with each other, or if it fails
 * to allocate memory.
 */
__ZEO_EXPORT bool zVec3DDataVoronoiDiagram(zVec3DData *data, zVoronoi3DList *vl);

/*! \brief print out edges of the faces of 3D Voronoi cells to the current position of a file (for debug) */
__ZEO_EXPORT void zVoronoi3DListFPrint(FILE *fp, const zVoronoi3DList *vl);

__END_DECLS

#ifdef __cplusplus
inline zDelaunayTetra3DList::~zDelaunayTetra3DList(){ this->destroy(); }
inline void zDelaunayTetra3DList::destroy(){ zDelaunayTetra3DListDestroy( this ); }
inline void zDelaunayTetra3DList::fprint(FILE *fp) const { zDelaunayTetra3DListFPrint( fp, this ); }
inline zVoronoi3DList::~zVoronoi3DList(){ this->destroy(); }
inline void zVoronoi3DList::destroy(){ zVoronoi3DListDestroy( this ); }
inline void zVoronoi3DList::fprint(FILE *fp) const { zVoronoi3DListFPrint( fp, this ); }

/* C++ aliases, which destroy the previous contents of the output */
namespace zeo {
inline bool delaunayTetrahedralize(zVec3DData *data, zDelaunayTetra3DList *tl){ zDelaunayTetra3DListDestroy( tl ); return zVec3DDataDelaunayTetrahedralize( data, tl ); }
inline bool voronoiDiagram(zVec3DData *data, zVoronoi3DList *vl){ zVoronoi3DListDestroy( vl ); return zVec3DDataVoronoiDiagram( data, vl ); }
} /* namespace zeo */
#endif /* __cplusplus */

#endif /* __ZEO_VORONOI3D_H__ */
