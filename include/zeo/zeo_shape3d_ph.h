/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_shape3d_ph - 3D shapes: polyhedron (for class abstraction).
 */

#ifdef ZEO_SHAPE_DECL_METHOD
zShape3D *allocPH(int num_vert, int num_face);
#else

#ifndef __ZEO_SHAPE3D_PH_H__
#define __ZEO_SHAPE3D_PH_H__

/* NOTE: never include this header file in user programs. */

__BEGIN_DECLS

/* methods for abstraction */
__ZEO_EXPORT zShape3DCom zeo_shape3d_ph_com;

#define zShape3DPH(shape) ( (zPH3D*)(shape)->body )

#define zShape3DVertNum(shape)      zPH3DVertNum(zShape3DPH(shape))
#define zShape3DVertBuf(shape)      zPH3DVertBuf(zShape3DPH(shape))
#define zShape3DVert(shape,i)       zPH3DVert(zShape3DPH(shape),i)
#define zShape3DFaceNum(shape)      zPH3DFaceNum(zShape3DPH(shape))
#define zShape3DFaceBuf(shape)      zPH3DFaceBuf(zShape3DPH(shape))
#define zShape3DFace(shape,i)       zPH3DFace(zShape3DPH(shape),i)

#define zShape3DFaceVert(shape,i,j) zPH3DFaceVert(zShape3DPH(shape),i,j)
#define zShape3DFaceNorm(shape,i)   zPH3DFaceNorm(zShape3DPH(shape),i)

/*! \brief convert a polyhedron to a NURBS surface.
 *
 * zPH3DToNURBS() converts a polyhedron \a ph to a NURBS surface \a nurbs, which exactly represents the
 * original faces. \a nurbs is allocated inside. The faces are connected into a strip of order 1, which
 * includes segments without area that go along edges to move from a face to another. The numbers of
 * slices are set so that zNURBS3DToPH() restores the original faces, though their order may change.
 * \return
 * zPH3DToNURBS() returns a pointer \a nurbs if it succeeds. If \a ph has no face, the faces are separated
 * into parts that do not share any vertices, or it fails to allocate memory, it returns the null pointer.
 * \notes
 * Vertices at the same position are distinguished from each other if they are stored separately.
 * zNURBS3DClosest() and other functions to compute the distance might fail to find the closest face,
 * since they start from a finite number of initial guesses. Use those of \a ph for accurate results.
 */
__ZEO_EXPORT zNURBS3D *zPH3DToNURBS(const zPH3D *ph, zNURBS3D *nurbs);

/*! \brief allocate memory for a polyhedron stored in a 3D shape.
 *
 * zShape3DPHAlloc() initializes a 3D shape \a shape as a polyhedron, and allocates memory for \a num_vert
 * vertices and \a num_face faces. The vertices and the faces are accessed by zShape3DVert() and
 * zShape3DFace(), respectively.
 * \return
 * zShape3DPHAlloc() returns a pointer \a shape if it succeeds. Otherwise, it returns the null pointer.
 */
__ZEO_EXPORT zShape3D *zShape3DPHAlloc(zShape3D *shape, int num_vert, int num_face);

__END_DECLS

#ifdef __cplusplus
inline zShape3D *zShape3D::allocPH(int num_vert, int num_face){ zShape3D shape; return zShape3DPHAlloc( &shape, num_vert, num_face ) ? move( shape ) : NULL; }
#endif /* __cplusplus */

#endif /* __ZEO_SHAPE3D_PH_H__ */

#endif /* ZEO_SHAPE_DECL_METHOD */
