"""Create a solver and its compatible shell matrix system together."""


def add_shell_solver(
    node, solver_type="CosseratBlockCholeskySolver", *, name="linear_solver", **options
):
    if solver_type != "CosseratBlockCholeskySolver":
        raise ValueError("The distributed scenes use CosseratBlockCholeskySolver")
    matrix = "CompressedRowSparseMatrixd"
    if not options.get("linearSystem"):
        system_name = name + "_system"
        system = node.getObject(system_name)
        if system is None:
            system = node.addObject(
                "CosseratMatrixLinearSystem", name=system_name, template=matrix
            )
        elif (
            system.getClassName() != "CosseratMatrixLinearSystem"
            or system.getTemplateName() != matrix
        ):
            raise ValueError(
                f"{system_name} is incompatible with {solver_type}: expected {matrix}"
            )
        options["linearSystem"] = system.getLinkPath()
    return node.addObject(solver_type, name=name, **options)
