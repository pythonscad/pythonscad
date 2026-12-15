"""Consumer-side typing contract for the packaged PythonSCAD API."""

from openscad import Openscad, cube
from pythonscad import MultiToolExporter, osimport, rounded_cube


solid: Openscad = cube(10)
rounded: Openscad = rounded_cube([20, 20, 20], r=2)
imported: Openscad = osimport("watermelon.svg", dpi=96)
colored_parts: dict[str, Openscad] = osimport(
    "watermelon.svg",
    split_by_color=True,
    dpi=96,
)

exporter = MultiToolExporter()
exporter.extend(colored_parts.items())
exporter.export(prefix="out/watermelon-", suffix=".stl", mkdir=True)
exporter.show()
exporter.show(render=True)

# faces()/edges() return a FrameList; f["matrix"] is a Frame
from openscad import hull
from pythonscad import Frame, FrameList

faces = cube(10).faces()
if faces is not None:
    up: FrameList[Openscad] = faces.facing([0, 0, 1])
    top: Openscad = up.max_along([0, 0, 1])
    top_frame: Frame = top["matrix"]
    side_frame: Frame = faces.facing([1, 0, 0]).max_along([1, 0, 0])["matrix"]
    line: Frame = top_frame.intersect(side_frame)
    corner: Frame = top_frame.intersect(side_frame, plane2=faces[0]["matrix"])
    plane: Frame = corner.combine(line=line)
    first_two: FrameList[Openscad] = faces.sort_along([0, 0, 1])[:2]
    normal: list[float] = plane.normal
    nbs: FrameList[Openscad] = faces.neighbors(top)
    face_id: int = top["face_id"]
    spike: Openscad = hull(top, corner)
    cloud: Openscad = hull([0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1])
    framed: Openscad = hull(cube(1), [corner, line])
    nested: Frame = top.intersect(faces[1].intersect(faces[2]))
    chained: Frame = top.intersect(faces[1]).intersect(faces[2])
    through: Frame = corner.combine(line)
    face_kind = top.kind
    cube_edges = cube(10).edges()
    if cube_edges is not None:
        vertical: FrameList[Openscad] = cube_edges.parallel([0, 0, 1])
        adjacent: list[int] = vertical[0]["face_ids"]
        sharpness: float = vertical[0]["angle"]
