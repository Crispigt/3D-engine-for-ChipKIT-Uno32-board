# 3D Engine for ChipKIT Uno32

A bare-metal 3D wireframe graphics engine written in C for the ChipKIT Uno32 microcontroller board with the Basic I/O Shield. Built as the final project for KTH's Computer Hardware Engineering course (`IS1500`), it renders interactive 3D geometry (moving and rotating a virtual camera around selectable 3D meshes) directly to the 128×32 OLED display buffer.

[Demo video](https://youtu.be/JvNljqAP_mc)

## Rendering pipeline

Each frame passes one of four hardcoded triangle meshes (cube, pyramid, block, or double pyramid) through a custom software pipeline built with 4×4 matrix math, vector operations, and lookup-table trigonometric approximations:

1. **World transformation:** Moves triangles from local space into world space using `Matrix_MakeRotationZ`, `Matrix_MakeRotationX`, and `Matrix_MakeTranslation`.
2. **Back-face culling:** Takes the dot product of each triangle's normal and the vector from the camera to the triangle, skipping faces pointed away from the camera to cut down work downstream.
3. **View transformation:** Applies camera yaw with `Matrix_MakeRotationY` and converts world coordinates into camera space with `Matrix_PointAt` and `Matrix_QuickInverse`, placing the camera at the origin facing down the positive Z-axis.
4. **Near-plane clipping:** Clips view-space triangles against the near plane (`z = 0.1`) via `Triangle_ClipAgainstPlane`, discarding or splitting triangles that cross behind the camera before projection.
5. **Perspective projection & screen mapping:** Projects triangles using `Matrix_MakeProjection` (field of view, aspect ratio, and near/far planes), performs perspective division, and scales and translates coordinates to the 128×32 display with the origin centered.
6. **Screen-boundary clipping:** Clips projected triangles against the four 128×32 screen edges via `Triangle_ClipAgainstPlane` so only on-screen triangles get rasterized.
7. **Rasterization:** Draws triangle edges in `drawTriangle` using Bresenham's line-drawing algorithm into the RAM pixel buffer.
8. **Display output:** Streams the 128×32 monochrome pixel buffer over SPI2 to the ChipKIT Basic I/O Shield OLED (`display_image`).

## Requirements

- ChipKIT Uno32 board with ChipKIT Basic I/O Shield
- [MCB32 toolchain](https://github.com/is1200-example-projects/mcb32tools/releases/) for compiling and deploying

## Credits & attribution

- Rendering pipeline inspired by OneLoneCoder's 3D graphics engine video series.
- `stubs.c`, `vectors.S`, `data.c`, `func.c` (with `display_image` widened to 128 px), `Makefile`, and parts of `main.c` and `header.h` are reused from the KTH `IS1500` course labs.
