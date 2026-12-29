/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_voronoi2d - 2D Voronoi diagram.
 */

#ifndef __ZEO_VORONOI2D_H__
#define __ZEO_VORONOI2D_H__

#include <zeo/zeo_bv2d.h>

/* 2D Delaunay triangulation */

/*! \struct zDelaunayTri2D
 * \brief 2D triangle class for Delaunay triangulation.
 */
ZDEF_STRUCT( __ZEO_CLASS_EXPORT, zDelaunayTri2D ){
  zTri2D t;               /*!< triangle, the vertices of which are in counterclockwise order */
  zDelaunayTri2D *adj[3]; /*!< adjacent triangles. adj[i] shares the edge from the i-th to the next vertex, and is the null pointer if the edge is on the convex hull. */
};
/*! \struct zDelaunayTri2DList
 * \brief list of triangles for Delaunay triangulation.
 *
 * In C++, the destructor frees all cells of the list. A cell taken out by deleteHead(), deleteTail() or
 * purge() has to be freed by the caller.
 */
#ifdef __cplusplus
ZEDA_DEF_LIST_CLASS( _zDelaunayTri2DList, zDelaunayTri2DListCell, zDelaunayTri2D );
struct zDelaunayTri2DList : public _zDelaunayTri2DList {
  ZEO_LIST_DEF_CLASS_METHOD( zDelaunayTri2DList, zDelaunayTri2DListCell )
  void fprint(FILE *fp = stdout) const;
  void fprintVoronoi(FILE *fp = stdout) const;
};
#else
ZEDA_DEF_LIST_CLASS( zDelaunayTri2DList, zDelaunayTri2DListCell, zDelaunayTri2D );
#endif /* __cplusplus */

__BEGIN_DECLS

#define zDelaunayTri2DListDestroy( l ) zListDestroy( zDelaunayTri2DListCell, l )

/*! \brief 2D Delaunay triangulation
 *
 * zVec2DDataDelaunayTriangulate() finds the Delaunay triangulation of a given set of 2D points \a data.
 * The result is stored as a list of triangles zDelaunayTri2D pointed by \a tl.
 * The triangles exactly cover the convex hull of the points without a tolerance.
 * If some points coincide with each other, only the first of them is used as a vertex.
 * If more than three points are on a circle, the triangulation is not unique. One of them is found.
 * \return
 * zVec2DDataDelaunayTriangulate() returns the true value if it succeeds. It returns the false value
 * and makes \a tl empty if the triangulation does not exist, namely, if all points are collinear or
 * coincide with each other, or if it fails to allocate memory.
 */
__ZEO_EXPORT bool zVec2DDataDelaunayTriangulate(zVec2DData *data, zDelaunayTri2DList *tl);

/*! \brief print out 2D triangles of a list to the current position of a file (for debug) */
__ZEO_EXPORT void zDelaunayTri2DListFPrint(FILE *fp, const zDelaunayTri2DList *tl);

/*! \brief print 2D Voronoi diagram from a set of 2D Delaunay triangles */
__ZEO_EXPORT void zDelaunayTri2DListVoronoi2DFPrint(FILE *fp, const zDelaunayTri2DList *tl);

__END_DECLS

/* 2D Voronoi diagram */

/*! \struct zVoronoi2DLoopData
 * \brief 2D Voronoi node class vor Voronoi diagram.
 */
ZDEF_STRUCT( __ZEO_CLASS_EXPORT, zVoronoi2DLoopData ){
  zVec2D node;    /*!< node */
  zDelaunayTri2D *t[2]; /*!< pointers to triangles from the node to the next */
};
ZEDA_DEF_LIST_CLASS( zVoronoi2DLoop, zVoronoi2DLoopCell, zVoronoi2DLoopData );

/*! \struct zVoronoi2DData
 * \brief 2D Voronoi cell class.
 */
ZDEF_STRUCT( __ZEO_CLASS_EXPORT, zVoronoi2DData ){
  zVec2D *seed;
  zVoronoi2DLoop loop;
};
/*! \struct zVoronoi2DList
 * \brief list of 2D Voronoi cells.
 *
 * In C++, the destructor frees all cells of the list and loops of them.
 */
#ifdef __cplusplus
ZEDA_DEF_LIST_CLASS( _zVoronoi2DList, zVoronoi2DCell, zVoronoi2DData );
struct zVoronoi2DList : public _zVoronoi2DList {
  ZEO_LIST_DEF_CLASS_METHOD( zVoronoi2DList, zVoronoi2DCell )
  void fprint(FILE *fp = stdout) const;
};
#else
ZEDA_DEF_LIST_CLASS( zVoronoi2DList, zVoronoi2DCell, zVoronoi2DData );
#endif /* __cplusplus */

__BEGIN_DECLS

/*! \brief destroy a list of 2D Voronoi cell */
__ZEO_EXPORT void zVoronoi2DListDestroy(zVoronoi2DList *vl);

/*! \brief 2D Voronoi diagram.
 *
 * zVec2DDataVoronoiDiagram() finds the Voronoi diagram of a given set of 2D points \a data.
 * The result is stored as a list of Voronoi cells zVoronoi2DCell pointed by \a vl.
 * Nodes of each cell are in clockwise order.
 * The cells of points on the convex hull, which are originally unbounded, are cut at a distance from
 * the points, so that they are closed convex polygons.
 * If some points coincide with each other, only the first of them has a cell.
 * \return
 * zVec2DDataVoronoiDiagram() returns the true value if it succeeds. It returns the false value and
 * makes \a vl empty if all points are collinear or coincide with each other, or if it fails to
 * allocate memory.
 */
__ZEO_EXPORT bool zVec2DDataVoronoiDiagram(zVec2DData *data, zVoronoi2DList *vl);

/*! \brief print a list of 2D Voronoi cells */
__ZEO_EXPORT void zVoronoi2DListFPrint(FILE *fp, const zVoronoi2DList *vl);

__END_DECLS

#ifdef __cplusplus
inline zDelaunayTri2DList::~zDelaunayTri2DList(){ this->destroy(); }
inline void zDelaunayTri2DList::destroy(){ zDelaunayTri2DListDestroy( this ); }
inline void zDelaunayTri2DList::fprint(FILE *fp) const { zDelaunayTri2DListFPrint( fp, this ); }
inline void zDelaunayTri2DList::fprintVoronoi(FILE *fp) const { zDelaunayTri2DListVoronoi2DFPrint( fp, this ); }
inline zVoronoi2DList::~zVoronoi2DList(){ this->destroy(); }
inline void zVoronoi2DList::destroy(){ zVoronoi2DListDestroy( this ); }
inline void zVoronoi2DList::fprint(FILE *fp) const { zVoronoi2DListFPrint( fp, this ); }
inline bool zVec2DData::delaunayTriangulate(zDelaunayTri2DList *tl){ zDelaunayTri2DListDestroy( tl ); return zVec2DDataDelaunayTriangulate( this, tl ); }
inline bool zVec2DData::voronoiDiagram(zVoronoi2DList *vl){ zVoronoi2DListDestroy( vl ); return zVec2DDataVoronoiDiagram( this, vl ); }
#endif /* __cplusplus */

#endif /* __ZEO_VORONOI2D_H__ */
