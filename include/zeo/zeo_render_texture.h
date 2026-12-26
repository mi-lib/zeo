/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_render_texture - rendering: texture map
 */

#ifndef __ZEO_RENDER_TEXTURE_H__
#define __ZEO_RENDER_TEXTURE_H__

#include <zeda/zeda_misc.h>
#include <zeo/zeo_elem2d.h>

enum{
  ZTEXTURE_COLOR,
  ZTEXTURE_BUMP,
};

/*! \struct zTexture
 * \brief texture class
 *
 * In C++, zTexture(nc,nt) allocates \a nc coordinates and \a nt triangular faces (see zTextureAlloc()),
 * and the destructor destroys the texture. It throws std::invalid_argument if \a nc or \a nt is not
 * positive, and std::bad_alloc if it fails to allocate memory. A texture cannot be copied, while it can
 * be moved and cloned. The methods return the same with the corresponding functions, where alloc() frees
 * the previous coordinates and faces in advance, fromZTK() destroys the previous texture in advance,
 * clone() destroys that of the given destination in advance, and init() does not free anything.
 * \note
 * An array of textures destroys the textures in it. See zTextureArray.
 */
ZDEF_STRUCT( __ZEO_CLASS_EXPORT, zTexture ){
  Z_NAMED_CLASS;
  uint id;           /*!< \brief identifier (for visualization) */
  uint id_bump;      /*!< \brief identifier for bump mapping */
  ubyte type;        /*!< \brief type of mapping (color mapping/bump mapping) */
  char *filename;    /*!< \brief name of the image source file */
  zVec2DArray coord; /*!< \brief array of coordinates */
  zTri2DArray face;  /*!< \brief array of triangular faces */
  int width;         /*!< \brief width of the texture image */
  int height;        /*!< \brief height of the texture image */
  double depth;      /*!< \brief depth of bumps (for bump mapping only) */
#ifdef __cplusplus
  zTexture();
  zTexture(int nc, int nt);
  zTexture(const zTexture &) = delete;
  zTexture(zTexture &&src) noexcept;
  zTexture &operator=(const zTexture &) = delete;
  ~zTexture();
  zTexture *init();
  zTexture *alloc(int nc, int nt);
  void destroy();
  zTexture *clone(zTexture *dest) const;
  zTexture *clone(zTexture &dest) const;
  int coordNum() const;
  int faceNum() const;
  zVec2D *setCoord(int i, double u, double v);
  zTri2D *setFace(int i, const zVec2D *v1, const zVec2D *v2, const zVec2D *v3);
  bool readFile(const char *filename);
  bool bumpReadFile(const char *filename);
  zTexture *fromZTK(ZTK *ztk);
  void fprintZTK(FILE *fp = stdout) const;
  static void setReadFunc(bool (* func)(zTexture *, const char *));
  static bool readFuncIsAssigned();
  static void setBumpReadFunc(bool (* func)(zTexture *, const char *));
  static bool bumpReadFuncIsAssigned();
#endif /* __cplusplus */
};

__BEGIN_DECLS

#define zTextureCoordNum(tex)      zArraySize(&(tex)->coord)
#define zTextureCoordBuf(tex)      zArrayBuf(&(tex)->coord)
#define zTextureCoord(tex,i)       zArrayElemNC(&(tex)->coord,i)
#define zTextureFaceNum(tex)       zArraySize(&(tex)->face)
#define zTextureFace(tex,i)        zArrayElemNC(&(tex)->face,i)
#define zTextureFaceCoord(tex,i,j) zTri2DVert( zTextureFace(tex,i), j )

/*! \brief initialize a texture */
#define zTextureInit(tex) do{\
  zNameSetPtr( tex, NULL );\
  (tex)->id = 0;\
  (tex)->id_bump = 0;\
  (tex)->type = ZTEXTURE_COLOR;\
  (tex)->filename = NULL;\
  zArrayInit( &(tex)->coord );\
  zArrayInit( &(tex)->face );\
  (tex)->width = (tex)->height = 0;\
  (tex)->depth = 1.0;\
} while(0)

/*! \brief texture file reader */
__ZEO_EXPORT bool (* __z_texture_read_file)(zTexture *, const char *);

/*! \brief set a texture file reader */
#define zTextureSetReadFunc(f)       ( __z_texture_read_file = (f) )

/*! \brief check if the texture file reader is assigned */
#define zTextureReadFuncIsAssigned() ( __z_texture_read_file ? true : false )

/*! \brief read a texture image file */
#define zTextureReadFile(t,f) ( __z_texture_read_file ? __z_texture_read_file( (t), (f) ) : false )

/*! \brief allocate coordinates and faces of a texture data */
__ZEO_EXPORT zTexture *zTextureAlloc(zTexture *texture, int nc, int nt);

/*! \brief set coordinates in a texture image */
__ZEO_EXPORT zVec2D *zTextureSetCoord(zTexture *texture, int i, double u, double v);

/*! \brief set a triangular face in a texure image */
__ZEO_EXPORT zTri2D *zTextureSetFace(zTexture *texture, int i, const zVec2D *v1, const zVec2D *v2, const zVec2D *v3);

/*! \brief destroy a texture */
__ZEO_EXPORT void zTextureDestroy(zTexture *texture);

/*! \brief clone a texture.
 *
 * zTextureClone() clones a texture \a org to another \a cln. The faces of \a cln refer to the
 * coordinates of \a cln. The identifiers for visualization are shared by \a org and \a cln.
 * \return
 * zTextureClone() returns a pointer \a cln, or the null pointer if it fails to allocate memory.
 */
__ZEO_EXPORT zTexture *zTextureClone(const zTexture *org, zTexture *cln);

/* bump mapping */

/*! \brief bump map file reader */
__ZEO_EXPORT bool (* __z_texture_bump_read_file)(zTexture *, const char *);

/*! \brief set a bump map texture file reader */
#define zTextureSetBumpReadFunc(f)   ( __z_texture_bump_read_file = (f) )

/*! \brief check if the texture file reader is assigned */
#define zTextureBumpReadFuncIsAssigned() ( __z_texture_bump_read_file ? true : false )

/*! \brief read a bump map image file */
#define zTextureBumpReadFile(t,f) ( __z_texture_bump_read_file ? __z_texture_bump_read_file( (t), (f) ) : false )

/* tag to identify a texture */
#define ZTK_TAG_ZEO_TEXTURE       "zeo::texture"

#define ZTK_KEY_ZEO_TEXTURE_NAME  "name"
#define ZTK_KEY_ZEO_TEXTURE_FILE  "file"
#define ZTK_KEY_ZEO_TEXTURE_TYPE  "type"
#define ZTK_KEY_ZEO_TEXTURE_DEPTH "depth"
#define ZTK_KEY_ZEO_TEXTURE_COORD "coord"
#define ZTK_KEY_ZEO_TEXTURE_FACE  "face"

/* decode a texture from a ZTK format processor. */
__ZEO_EXPORT zTexture *zTextureFromZTK(zTexture *texture, ZTK *ztk);

/* print out a texture to the current stream of a file. */
__ZEO_EXPORT void zTextureFPrintZTK(FILE *fp, const zTexture *texture);

/*! \struct zTextureArray
 * \brief array class of a set of textures.
 *
 * In C++, the destructor destroys all elements of the array.
 */
#ifdef __cplusplus
ZEDA_DEF_ARRAY_CLASS( _zTextureArray, zTexture );
struct zTextureArray : public _zTextureArray {
  ZEO_ARRAY_DEF_CLASS_METHOD( zTextureArray, zTexture )
};
#else
ZEDA_DEF_ARRAY_CLASS( zTextureArray, zTexture );
#endif /* __cplusplus */

__END_DECLS

#ifdef __cplusplus
/* C++ methods */
inline zTexture::zTexture(){ zTextureInit( this ); }
inline zTexture::zTexture(int nc, int nt) : zTexture(){
  if( nc < 1 || nt < 1 ) throw std::invalid_argument( "zTexture: invalid number of coordinates or faces" );
  if( !zTextureAlloc( this, nc, nt ) ) throw std::bad_alloc();
}
inline zTexture::zTexture(zTexture &&src) noexcept : zTexture(){
  zNameSetPtr( this, zNamePtr(&src) );
  id = src.id;
  id_bump = src.id_bump;
  type = src.type;
  filename = src.filename;
  zArrayMoveTo( &src.coord, &coord );
  zArrayMoveTo( &src.face, &face );
  width = src.width;
  height = src.height;
  depth = src.depth;
  zTextureInit( &src );
}
inline zTexture::~zTexture(){ zTextureDestroy( this ); }
inline zTexture *zTexture::init(){ zTextureInit( this ); return this; }
inline zTexture *zTexture::alloc(int nc, int nt){
  zArrayFree( &coord );
  zArrayFree( &face );
  return zTextureAlloc( this, nc, nt );
}
inline void zTexture::destroy(){ zTextureDestroy( this ); }
inline zTexture *zTexture::clone(zTexture *dest) const {
  if( dest == this ) return dest;
  zTextureDestroy( dest );
  return zTextureClone( this, dest );
}
inline zTexture *zTexture::clone(zTexture &dest) const { return clone( &dest ); }
inline int zTexture::coordNum() const { return zTextureCoordNum( this ); }
inline int zTexture::faceNum() const { return zTextureFaceNum( this ); }
inline zVec2D *zTexture::setCoord(int i, double u, double v){ return zTextureSetCoord( this, i, u, v ); }
inline zTri2D *zTexture::setFace(int i, const zVec2D *v1, const zVec2D *v2, const zVec2D *v3){ return zTextureSetFace( this, i, v1, v2, v3 ); }
inline bool zTexture::readFile(const char *filename){ return zTextureReadFile( this, filename ); }
inline bool zTexture::bumpReadFile(const char *filename){ return zTextureBumpReadFile( this, filename ); }
inline zTexture *zTexture::fromZTK(ZTK *ztk){
  zTextureDestroy( this );
  return zTextureFromZTK( this, ztk );
}
inline void zTexture::fprintZTK(FILE *fp) const { zTextureFPrintZTK( fp, this ); }
inline void zTexture::setReadFunc(bool (* func)(zTexture *, const char *)){ zTextureSetReadFunc( func ); }
inline bool zTexture::readFuncIsAssigned(){ return zTextureReadFuncIsAssigned(); }
inline void zTexture::setBumpReadFunc(bool (* func)(zTexture *, const char *)){ zTextureSetBumpReadFunc( func ); }
inline bool zTexture::bumpReadFuncIsAssigned(){ return zTextureBumpReadFuncIsAssigned(); }
#endif /* __cplusplus */

#endif /* __ZEO_RENDER_TEXTURE_H__ */
