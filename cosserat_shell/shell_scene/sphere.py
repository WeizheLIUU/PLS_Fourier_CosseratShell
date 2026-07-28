"""Reference meshes for rigid sphere examples."""

import math


def sphere_offsets(radius, rings, segments):
    rings = max(3, int(rings))
    segments = max(6, int(segments))
    points = []
    for ring in range(rings + 1):
        polar = math.pi * ring / rings
        for segment in range(segments):
            azimuth = 2.0 * math.pi * segment / segments
            points.append([
                radius * math.sin(polar) * math.cos(azimuth),
                radius * math.sin(polar) * math.sin(azimuth),
                radius * math.cos(polar),
            ])
    return points


def sphere_triangles(rings, segments):
    rings = max(3, int(rings))
    segments = max(6, int(segments))
    triangles = []
    for ring in range(rings):
        start = ring * segments
        following = (ring + 1) * segments
        for segment in range(segments):
            next_segment = (segment + 1) % segments
            triangles.extend([[start + segment, start + next_segment, following + next_segment], [start + segment, following + next_segment, following + segment]])
    return triangles


def rigid_position(center):
    return [[center[0], center[1], center[2], 0.0, 0.0, 0.0, 1.0]]
