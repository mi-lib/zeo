/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_vec2d_data - abstract class of a set of 2D vectors.
 */

#ifndef __ZEO_VEC2D_DATA_H__
#define __ZEO_VEC2D_DATA_H__

#include <zeo/zeo_frame2d.h>
#include <zeo/zeo_elem2d.h>
#include <zeo/zeo_vecxd_data.h>

/* NOTE: never include this header file in user programs. */

#ifdef __cplusplus
ZDECL_STRUCT( zPG2D );
ZDECL_STRUCT( zDelaunayTri2DList );
ZDECL_STRUCT( zVoronoi2DList );
#endif /* __cplusplus */

ZEO_VECXD_DATA_METHOD_DEF_STRUCT( 2D );

/*! \struct zVec2DData
 * \brief a set of 2D vectors.
 *
 * In C++, zVec2DData() creates an empty set, to which vectors can be added after calling initArray(),
 * initList() or initAddrList(). The destructor destroys the set. A set cannot be copied, while it can
 * be moved. initXXX() and assignXXX() destroy the previous set in advance.
 * Methods that output a set of vectors, a list or a polygon also destroy the previous contents of the
 * output in advance. Hence, the output must be neither the set itself nor what the set refers to.
 * nearestNeighbor(point) returns a pointer to the nearest neighbor, or the null pointer if the set is
 * empty.
 */
ZDEF_DECLED_STRUCT( __ZEO_CLASS_EXPORT, zVec2DData ){
  ZEO_VECXD_DATA_DEF_PROPERTY( 2D )
#ifdef __cplusplus
  ZEO_VECXD_DATA_DEF_CLASS_METHOD( 2D )
  /* bounding volumes */
  zAABox2D *aabb(zAABox2D *bb, zVec2D **vp = NULL);
  zAABox2D aabb();
  int boundingBall(zDisk2D *bb, zVec2D **vp = NULL);
  zPG2D *convexHull(zPG2D *ch);
  /* Delaunay triangulation and Voronoi diagram */
  bool delaunayTriangulate(zDelaunayTri2DList *tl);
  bool voronoiDiagram(zVoronoi2DList *vl);
#endif /* __cplusplus */
};

__BEGIN_DECLS

/*! \brief manipulate a set of 2D vectors.
 *
 * zVec2DDataAdd() adds a vector \a v to a set of vectors \a data. It does not depend on the
 * cursor to visit vectors.
 *
 * zVec2DDataRewind() moves the cursor of \a data to the first vector. It does not empty \a data.
 * zVec2DDataPeek() refers to the vector at the cursor of \a data.
 * zVec2DDataFetch() refers to the vector at the cursor of \a data, and moves the cursor to the
 * next vector.
 *
 * Call zVec2DDataRewind() before visiting vectors, since zVec2DDataAdd() does not update the
 * cursor.
 * \return
 * zVec2DDataAdd() returns the false value if \a data is an array filled to the capacity, or if
 * the vectors are assigned from outside. Otherwise, it returns the true value.
 *
 * zVec2DDataPeek() and zVec2DDataFetch() return a pointer to the vector, or the null pointer if all
 * vectors have been visited.
 */
#define zVec2DDataDestroy(data)  zVecXDDataDestroy(data)
#define zVec2DDataSize(data)     zVecXDDataSize(data)
#define zVec2DDataCapacity(data) zVecXDDataCapacity(data)
#define zVec2DDataIsEmpty(data)  zVecXDDataIsEmpty(data)
#define zVec2DDataAdd(data,v)    zVecXDDataAdd(data,v)
#define zVec2DDataRewind(data)   zVecXDDataRewind(data)
#define zVec2DDataPeek(data)     zVecXDDataPeek(data)
#define zVec2DDataFetch(data)    zVecXDDataFetch(data)

/*! \brief initialize 2D vector data as an array. */
__ZEO_EXPORT ZEO_VECXD_DATA_INIT_ARRAY_PROTOTYPE( 2D );

/*! \brief initialize 2D vector data as a list. */
__ZEO_EXPORT ZEO_VECXD_DATA_INIT_LIST_PROTOTYPE( 2D );

/*! \brief initialize 2D vector data as a list of addresses. */
__ZEO_EXPORT ZEO_VECXD_DATA_INIT_ADDRLIST_PROTOTYPE( 2D );

/*! \brief directly assign an array to 2D vector data. */
__ZEO_EXPORT ZEO_VECXD_DATA_ASSIGN_ARRAY_DIRECT_PROTOTYPE( 2D );

/*! \brief assign an array to 2D vector data. */
__ZEO_EXPORT ZEO_VECXD_DATA_ASSIGN_ARRAY_PROTOTYPE( 2D );

/*! \brief assign a list to 2D vector data. */
__ZEO_EXPORT ZEO_VECXD_DATA_ASSIGN_LIST_PROTOTYPE( 2D );

/*! \brief assign a list of addresses to 2D vector data. */
__ZEO_EXPORT ZEO_VECXD_DATA_ASSIGN_ADDRLIST_PROTOTYPE( 2D );

/*! \brief create a list of addresses of 2D vectors of data. */
__ZEO_EXPORT ZEO_VECXD_DATA_TO_ADDRLIST_PROTOTYPE( 2D );

/*! \brief find an identical vector in a set of 2D vectors. */
__ZEO_EXPORT ZEO_VECXD_DATA_FIND_PROTOTYPE( 2D );

/*! \brief transform points in a set of 2D vectors. */
__ZEO_EXPORT ZEO_VECXD_DATA_XFORM_PROTOTYPE( 2D );

/*! \brief a naive algorithm to find the nearest neighbor in a set of 2D vectors. */
__ZEO_EXPORT ZEO_VECXD_DATA_NN_PROTOTYPE( 2D );

/*! \brief a naive algorithm to find vicinity of a point in a set of 2D vectors. */
__ZEO_EXPORT ZEO_VECXD_DATA_VICINITY_PROTOTYPE( 2D );

/*! \brief support map of a set of 2D points with respect to a direction vector. */
__ZEO_EXPORT ZEO_VECXD_DATA_SUPPORTMAP_PROTOTYPE( 2D );

/*! \brief print out a set of 2D vectors. */
__ZEO_EXPORT ZEO_VECXD_DATA_FPRINT_PROTOTYPE( 2D );
#define zVec2DDataPrint(data) zVecXDDataPrint( 2D, data )

/*! \brief print out values of a set of 2D vectors. */
__ZEO_EXPORT ZEO_VECXD_DATA_VALUE_FPRINT_PROTOTYPE( 2D );
#define zVec2DDataValuePrint(data) zVecXDDataValuePrint( 2D, data )

__END_DECLS

#endif /* __ZEO_VEC2D_DATA_H__ */
