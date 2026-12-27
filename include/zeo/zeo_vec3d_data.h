/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_vec3d_data - abstract class of a set of 3D vectors.
 */

#ifndef __ZEO_VEC3D_DATA_H__
#define __ZEO_VEC3D_DATA_H__

#include <zeo/zeo_ep.h>
#include <zeo/zeo_elem3d.h>
#include <zeo/zeo_vecxd_data.h>

#ifdef __cplusplus
ZDECL_STRUCT( zPH3D );
ZDECL_STRUCT( zEllips3D );
ZDECL_STRUCT( zVec3DTree );
ZDECL_STRUCT( zVec3DOctree );
#endif /* __cplusplus */

ZEO_VECXD_DATA_METHOD_DEF_STRUCT( 3D );

/*! \struct zVec3DData
 * \brief a set of 3D vectors.
 *
 * In C++, zVec3DData() creates an empty set, to which vectors can be added after calling initArray(),
 * initList() or initAddrList(). The destructor destroys the set. A set cannot be copied, while it can
 * be moved. initXXX(), assignXXX(), freadPCD() and readPCD() destroy the previous set in advance.
 * Methods that output a set of vectors, a list, a tree, an octree or a polyhedron also destroy the
 * previous contents of the output in advance. Hence, the output must be neither the set itself nor what
 * the set refers to. nearestNeighbor(point) returns a pointer to the nearest neighbor, or the null
 * pointer if the set is empty. barycenter() and aabb() return zeros if the set is empty.
 */
ZDEF_DECLED_STRUCT( __ZEO_CLASS_EXPORT, zVec3DData ){
  ZEO_VECXD_DATA_DEF_PROPERTY( 3D )
#ifdef __cplusplus
  ZEO_VECXD_DATA_DEF_CLASS_METHOD( 3D )
  /* conversion */
  zVec3DTree *toTree(zVec3DTree *tree);
  zVec3DOctree *toOctree(zVec3DOctree *octree, double xmin, double ymin, double zmin, double xmax, double ymax, double zmax, double resolution);
  /* statistics */
  zVec3D *barycenter(zVec3D *center);
  zVec3D barycenter();
  bool cov(const zVec3D *center, zMat3D *cov);
  bool cov(const zVec3D &center, zMat3D *cov);
  bool baryCov(zVec3D *center, zMat3D *cov);
  bool pca(const zVec3D *center, double eval[3], zVec3D evec[3]);
  bool pca(const zVec3D &center, double eval[3], zVec3D evec[3]);
  bool baryPCA(zVec3D *center, double eval[3], zVec3D evec[3]);
  zFrame3D *pcaFrame(zFrame3D *frame);
  zVec3D *meanNormal(const zVec3D *center, zVec3D *normal);
  zVec3D *meanNormal(const zVec3D &center, zVec3D *normal);
  zPlane3D *meanPlane(zVec3D *center, zPlane3D *plane);
  /* bounding volumes */
  zAABox3D *aabb(zAABox3D *bb, zVec3D **vp = NULL);
  zAABox3D aabb();
  zAABox3D *aabbXform(zAABox3D *bb, const zFrame3D *frame);
  zAABox3D *aabbXform(zAABox3D *bb, const zFrame3D &frame);
  zBox3D *obb(zBox3D *obb);
  int boundingBall(zSphere3D *bb, zVec3D **vp = NULL);
  zEllips3D *boundingEllips(zEllips3D *be);
  zPH3D *convexHull(zPH3D *ch);
  zPH3D *convexHullSimplify(zPH3D *ch, double tol);
  /* registration */
  zVec3DData *normalVec(double radius, zVec3DData *normaldata);
  zFrame3D *identFrame(zVec3DData *dest, zFrame3D *frame);
  zFrame3D *icp(zVec3DData *dest, zFrame3D *frame, double sample_rate, double tol);
  /* read/write of PCD files */
  bool freadPCD(FILE *fp);
  bool readPCD(const char filename[]);
  bool fwritePCD(FILE *fp, const char *format);
  bool writePCD(const char filename[], const char *format);
#endif /* __cplusplus */
};

__BEGIN_DECLS

/*! \brief manipulate a set of 3D vectors.
 *
 * zVec3DDataAdd() adds a vector \a v to a set of vectors \a data. It does not depend on the
 * cursor to visit vectors.
 *
 * zVec3DDataRewind() moves the cursor of \a data to the first vector. It does not empty \a data.
 * zVec3DDataPeek() refers to the vector at the cursor of \a data.
 * zVec3DDataFetch() refers to the vector at the cursor of \a data, and moves the cursor to the
 * next vector.
 *
 * Call zVec3DDataRewind() before visiting vectors, since zVec3DDataAdd() does not update the
 * cursor.
 * \return
 * zVec3DDataAdd() returns the false value if \a data is an array filled to the capacity, or if
 * the vectors are assigned from outside. Otherwise, it returns the true value.
 *
 * zVec3DDataPeek() and zVec3DDataFetch() return a pointer to the vector, or the null pointer if all
 * vectors have been visited.
 */
#define zVec3DDataDestroy(data)  zVecXDDataDestroy(data)
#define zVec3DDataSize(data)     zVecXDDataSize(data)
#define zVec3DDataCapacity(data) zVecXDDataCapacity(data)
#define zVec3DDataIsEmpty(data)  zVecXDDataIsEmpty(data)
#define zVec3DDataAdd(data,v)    zVecXDDataAdd(data,v)
#define zVec3DDataRewind(data)   zVecXDDataRewind(data)
#define zVec3DDataPeek(data)     zVecXDDataPeek(data)
#define zVec3DDataFetch(data)    zVecXDDataFetch(data)

/*! \brief initialize 3D vector data as an array. */
__ZEO_EXPORT ZEO_VECXD_DATA_INIT_ARRAY_PROTOTYPE( 3D );

/*! \brief initialize 3D vector data as a list. */
__ZEO_EXPORT ZEO_VECXD_DATA_INIT_LIST_PROTOTYPE( 3D );

/*! \brief initialize 3D vector data as a list of addresses. */
__ZEO_EXPORT ZEO_VECXD_DATA_INIT_ADDRLIST_PROTOTYPE( 3D );

/*! \brief directly assign an array to 3D vector data. */
__ZEO_EXPORT ZEO_VECXD_DATA_ASSIGN_ARRAY_DIRECT_PROTOTYPE( 3D );

/*! \brief assign an array to 3D vector data. */
__ZEO_EXPORT ZEO_VECXD_DATA_ASSIGN_ARRAY_PROTOTYPE( 3D );

/*! \brief assign a list to 3D vector data. */
__ZEO_EXPORT ZEO_VECXD_DATA_ASSIGN_LIST_PROTOTYPE( 3D );

/*! \brief assign a list of addresses to 3D vector data. */
__ZEO_EXPORT ZEO_VECXD_DATA_ASSIGN_ADDRLIST_PROTOTYPE( 3D );

/*! \brief create a list of addresses of 3D vectors of data. */
__ZEO_EXPORT ZEO_VECXD_DATA_TO_ADDRLIST_PROTOTYPE( 3D );

/*! \brief find an identical vector in a set of 3D vectors. */
__ZEO_EXPORT ZEO_VECXD_DATA_FIND_PROTOTYPE( 3D );

/*! \brief transform points in a set of 3D vectors. */
__ZEO_EXPORT ZEO_VECXD_DATA_XFORM_PROTOTYPE( 3D );

/*! \brief a naive algorithm to find the nearest neighbor in a set of 3D vectors. */
__ZEO_EXPORT ZEO_VECXD_DATA_NN_PROTOTYPE( 3D );

/*! \brief a naive algorithm to find vicinity of a point in a set of 3D vectors. */
__ZEO_EXPORT ZEO_VECXD_DATA_VICINITY_PROTOTYPE( 3D );

/*! \brief support map of a set of 3D points with respect to a direction vector. */
__ZEO_EXPORT ZEO_VECXD_DATA_SUPPORTMAP_PROTOTYPE( 3D );

/*! \brief print out a set of 3D vectors. */
__ZEO_EXPORT ZEO_VECXD_DATA_FPRINT_PROTOTYPE( 3D );
#define zVec3DDataPrint(data) zVecXDDataPrint( 3D, data )

/*! \brief print out values of a set of 3D vectors. */
__ZEO_EXPORT ZEO_VECXD_DATA_VALUE_FPRINT_PROTOTYPE( 3D );
#define zVec3DDataValuePrint(data) zVecXDDataValuePrint( 3D, data )

__END_DECLS

#include <zeo/zeo_vec3d_tree.h>   /* kd-tree with k=3 */
#include <zeo/zeo_vec3d_octree.h> /* octree */

#include <zeo/zeo_vec3d_pca.h>
#include <zeo/zeo_vec3d_pcd.h>

#endif /* __ZEO_VEC3D_DATA_H__ */
