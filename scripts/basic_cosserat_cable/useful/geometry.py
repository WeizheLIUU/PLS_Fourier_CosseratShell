from typing import List

from useful.params import BeamGeometryParameters


def calculate_beam_parameters(beamGeoParams):
    if not all(hasattr(beamGeoParams, attr)
               for attr in ["init_pos", "beamLength", "nbSection"]):
        raise ValueError(
            "beamGeoParams must have init_pos, beamLength, and nbSection.")

    total_length = float(beamGeoParams.beamLength)
    nb_sections = int(beamGeoParams.nbSection)
    x, y, z = beamGeoParams.init_pos

    if nb_sections <= 0:
        raise ValueError("nbSection must be a positive integer.")

    length_s = total_length / nb_sections
    bending_state = []
    section_lengths = []
    curv_abs_input = [float(x)]
    current = float(x)

    for _ in range(nb_sections):
        bending_state.append([0.0, 0.0, 0.0])
        section_lengths.append(length_s)
        current += length_s
        curv_abs_input.append(current)
    curv_abs_input[nb_sections] = total_length + float(x)

    return bending_state, curv_abs_input, section_lengths


def calculate_frame_parameters(beamGeoParams):
    if not all(hasattr(beamGeoParams, attr)
               for attr in ["init_pos", "beamLength", "nbFrames"]):
        raise ValueError(
            "beamGeoParams must have init_pos, beamLength, and nbFrames.")

    x, y, z = beamGeoParams.init_pos
    total_length = float(beamGeoParams.beamLength)
    nb_frames = int(beamGeoParams.nbFrames)

    if nb_frames <= 0:
        raise ValueError("nbFrames must be a positive integer.")

    length_f = total_length / nb_frames
    frames_f = []
    curv_abs_output = []
    cable_position = []

    for i in range(nb_frames):
        s = i * length_f
        frames_f.append([s + x, y, z, 0.0, 0.0, 0.0, 1.0])
        cable_position.append([s + x, y, z])
        curv_abs_output.append(s + x)

    frames_f.append([total_length + x, y, z, 0.0, 0.0, 0.0, 1.0])
    cable_position.append([total_length + x, y, z])
    curv_abs_output.append(total_length + x)

    return frames_f, curv_abs_output, cable_position


def generate_edge_list(cable3DPos: List[List[float]]) -> list[list[int]]:
    return [[i, i + 1] for i in range(max(0, len(cable3DPos) - 1))]


class CosseratGeometry:
    def __init__(self, beamGeoParams):
        if not isinstance(beamGeoParams, BeamGeometryParameters):
            raise ValueError(
                "beamGeoParams must be an instance of BeamGeometryParameters.")

        self.bendingState, self.curv_abs_inputS, self.sectionsLengthList = (
            calculate_beam_parameters(beamGeoParams))
        self.framesF, self.curv_abs_outputF, self.cable_positionF = (
            calculate_frame_parameters(beamGeoParams))
