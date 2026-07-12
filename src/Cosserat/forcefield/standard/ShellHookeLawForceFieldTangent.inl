	void addForceOnly(AssemblyResult &result, const double weight, const std::vector<int> &active, const Cache &cache) const
	{
		const Eigen::VectorXd fLocal = weight * cache.Bpcs.transpose() * cache.S;
		for (Eigen::Index i = 0; i < fLocal.size(); ++i)
			result.force[active[static_cast<std::size_t>(i)]] += fLocal[i];
	}

	void addBaseVector(AssemblyResult &result,
					   const unsigned int rod,
					   const Eigen::Ref<const Eigen::VectorXd> local) const
	{
		const Eigen::Index base = static_cast<Eigen::Index>(rod) * 6;
		if (!result.hasBaseTerms || local.size() < 6 || base + 6 > result.baseForce.size())
			return;
		result.baseForce.segment(base, 6).noalias() += local.segment(0, 6);
	}

	void addBaseMatrixBlock(MatXd &target,
							const unsigned int rowRod,
							const unsigned int colRod,
							const Eigen::Ref<const MatXd> block) const
	{
		const Eigen::Index row = static_cast<Eigen::Index>(rowRod) * 6;
		const Eigen::Index col = static_cast<Eigen::Index>(colRod) * 6;
		if (block.rows() != 6 || block.cols() != 6
			|| row + 6 > target.rows() || col + 6 > target.cols())
			return;
		target.block(row, col, 6, 6).noalias() += block;
	}

	void addQBaseMatrixBlock(MatXd &target,
							 const unsigned int qRod,
							 const unsigned int baseRod,
							 const Eigen::Index qRows,
							 const Eigen::Ref<const MatXd> block) const
	{
		const Eigen::Index qBase = static_cast<Eigen::Index>(qRod) * rodDofCount();
		const Eigen::Index bBase = static_cast<Eigen::Index>(baseRod) * 6;
		if (block.rows() != qRows || block.cols() != 6
			|| qRows < 0
			|| qBase + qRows > target.rows()
			|| bBase + 6 > target.cols())
			return;
		target.block(qBase, bBase, qRows, 6).noalias() += block;
	}

	void addBaseQMatrixBlock(MatXd &target,
							 const unsigned int baseRod,
							 const unsigned int qRod,
							 const Eigen::Index qRows,
							 const Eigen::Ref<const MatXd> block) const
	{
		const Eigen::Index bBase = static_cast<Eigen::Index>(baseRod) * 6;
		const Eigen::Index qBase = static_cast<Eigen::Index>(qRod) * rodDofCount();
		if (block.rows() != 6 || block.cols() != qRows
			|| qRows < 0
			|| bBase + 6 > target.rows()
			|| qBase + qRows > target.cols())
			return;
		target.block(bBase, qBase, 6, qRows).noalias() += block;
	}

	void addBaseForceOnly(AssemblyResult &result,
						  const double weight,
						  const StripAssemblyContext &context,
						  const ShellState &state,
						  const std::vector<Transform> &bases,
						  const Vec12d &S,
						  const SectionStrains &q,
						  const GaussPoint &gp) const
	{
		SOFA_UNUSED(context);
		if (!result.hasBaseTerms)
			return;
		const Mat12x Bbase = jacobianXiBaseFiniteDifference(q, bases, gp);
		const Eigen::VectorXd fBase = weight * Bbase.transpose() * S;
		addBaseVector(result, state.leftRod, fBase.segment(0, 6));
		addBaseVector(result, state.rightRod, fBase.segment(6, 6));
	}

		void addBaseForceAndTangent(AssemblyResult &result,
									const double weight,
									const StripAssemblyContext &context,
									const Cache &cache,
								const ShellState &state,
								const std::vector<Transform> &bases,
								const Mat12d &materialH,
								const SectionStrains &q,
								const GaussPoint &gp) const
	{
		if (!result.hasBaseTerms)
			return;
		const Mat12x Bbase = jacobianXiBaseFiniteDifference(q, bases, gp);
		const Eigen::VectorXd fBase = weight * Bbase.transpose() * cache.S;
		addBaseVector(result, state.leftRod, fBase.segment(0, 6));
		addBaseVector(result, state.rightRod, fBase.segment(6, 6));

		if (result.baseTangent.size() == 0 || result.qBaseTangent.size() == 0 || result.baseQTangent.size() == 0)
			return;

		const Mat12x HBbase = materialH * Bbase;
		const MatXd Kbb = weight * Bbase.transpose() * HBbase;
		addBaseMatrixBlock(result.baseTangent, state.leftRod, state.leftRod, Kbb.block(0, 0, 6, 6));
		addBaseMatrixBlock(result.baseTangent, state.leftRod, state.rightRod, Kbb.block(0, 6, 6, 6));
		addBaseMatrixBlock(result.baseTangent, state.rightRod, state.leftRod, Kbb.block(6, 0, 6, 6));
		addBaseMatrixBlock(result.baseTangent, state.rightRod, state.rightRod, Kbb.block(6, 6, 6, 6));

		const Eigen::Index p = cache.compactRows;
		if (p <= 0 || cache.Bpcs.cols() != 2 * p)
			return;
		const MatXd Kqb = weight * cache.Bpcs.transpose() * HBbase;
		addQBaseMatrixBlock(result.qBaseTangent, context.leftRod, state.leftRod, p, Kqb.block(0, 0, p, 6));
		addQBaseMatrixBlock(result.qBaseTangent, context.leftRod, state.rightRod, p, Kqb.block(0, 6, p, 6));
		addQBaseMatrixBlock(result.qBaseTangent, context.rightRod, state.leftRod, p, Kqb.block(p, 0, p, 6));
		addQBaseMatrixBlock(result.qBaseTangent, context.rightRod, state.rightRod, p, Kqb.block(p, 6, p, 6));

		addBaseQMatrixBlock(result.baseQTangent, state.leftRod, context.leftRod, p, Kqb.block(0, 0, p, 6).transpose());
		addBaseQMatrixBlock(result.baseQTangent, state.rightRod, context.leftRod, p, Kqb.block(0, 6, p, 6).transpose());
		addBaseQMatrixBlock(result.baseQTangent, state.leftRod, context.rightRod, p, Kqb.block(p, 0, p, 6).transpose());
		addBaseQMatrixBlock(result.baseQTangent, state.rightRod, context.rightRod, p, Kqb.block(p, 6, p, 6).transpose());
		}

		Mat12x jacobianXiBaseFiniteDifference(const SectionStrains &q,
											  const std::vector<Transform> &bases,
											  const GaussPoint &gp) const
		{
			Mat12x B = Mat12x::Zero(12, 12);
			if (gp.strip >= stripTopologyCache.size())
				return B;
			const auto &topo = stripTopologyCache[gp.strip];
			if (topo.leftRod >= bases.size() || topo.rightRod >= bases.size())
				return B;

			const auto columnDof = [&](const Eigen::Index localCol) {
				if (localCol < 6)
					return static_cast<Eigen::Index>(topo.leftRod) * 6 + localCol;
				return static_cast<Eigen::Index>(topo.rightRod) * 6 + (localCol - 6);
			};

			for (Eigen::Index col = 0; col < 12; ++col) {
				const Eigen::Index dof = columnDof(col);
				const double eps = baseFiniteDifferenceStep(dof);
				std::vector<Transform> plusBases = bases;
				std::vector<Transform> minusBases = bases;
				perturbBase(plusBases, dof, eps);
				perturbBase(minusBases, dof, -eps);
				const StartPoses startsPlus = Cosserat::shell::rodStartPoses(q, plusBases, rodXNodes);
				const StartPoses startsMinus = Cosserat::shell::rodStartPoses(q, minusBases, rodXNodes);
				const ShellState plus = shellStrainAt(q, startsPlus, gp.strip, gp.x, gp.lambda);
				const ShellState minus = shellStrainAt(q, startsMinus, gp.strip, gp.x, gp.lambda);
				B.col(col).noalias() = (plus.Xi - minus.Xi) / (2.0 * eps);
			}
			return B;
		}

		double baseFiniteDifferenceStep(const Eigen::Index dof) const
		{
			const bool angular = (dof % 6) >= 3;
			return angular ? 1.0e-6 : 1.0e-6 * std::max(1.0, std::abs(length));
		}

		void perturbBase(std::vector<Transform> &dst,
						 const Eigen::Index dof,
						 const double delta) const
		{
			const std::size_t rod = static_cast<std::size_t>(dof / 6);
			const int component = static_cast<int>(dof % 6);
			if (rod >= dst.size())
				return;
			if (component < 3) {
				dst[rod].r[component] += delta;
				return;
			}
			Vec3d axis = Vec3d::Zero();
			axis[component - 3] = 1.0;
			dst[rod].R = so3Exp(delta * axis) * dst[rod].R;
		}

		Eigen::VectorXd finiteDifferenceBaseForce(const VecCoord &x,
												 const std::vector<Transform> &bases) const
		{
			const Eigen::Index bDofs = static_cast<Eigen::Index>(baseDofCount());
			Eigen::VectorXd force = Eigen::VectorXd::Zero(bDofs);
			for (Eigen::Index col = 0; col < bDofs; ++col) {
				const double eps = baseFiniteDifferenceStep(col);
				std::vector<Transform> plusBases = bases;
				std::vector<Transform> minusBases = bases;
				perturbBase(plusBases, col, eps);
				perturbBase(minusBases, col, -eps);
				const AssemblyResult plus = assemble(x, plusBases, false, false, false);
				const AssemblyResult minus = assemble(x, minusBases, false, false, false);
				force[col] = (plus.energy - minus.energy) / (2.0 * eps);
			}
			return force;
		}

		void fillFiniteDifferenceBaseForce(AssemblyResult &result,
										   const VecCoord &x,
										   const std::vector<Transform> &bases) const
		{
			if (!result.hasBaseTerms
				|| result.baseForce.size() != static_cast<Eigen::Index>(baseDofCount()))
				return;
			result.baseForce = finiteDifferenceBaseForce(x, bases);
		}

		void fillFiniteDifferenceBaseTangent(AssemblyResult &result,
											 const VecCoord &x,
											 const std::vector<Transform> &bases) const
		{
			if (!result.hasBaseTerms
				|| result.qBaseTangent.size() == 0
				|| result.baseQTangent.size() == 0
				|| result.baseTangent.size() == 0)
				return;

			const Eigen::Index qDofs = static_cast<Eigen::Index>(qSize());
			const Eigen::Index bDofs = static_cast<Eigen::Index>(baseDofCount());
			if (result.force.size() != qDofs || result.baseForce.size() != bDofs)
				return;

			result.qBaseTangent.setZero();
			result.baseQTangent.setZero();
			result.baseTangent.setZero();

			const auto qResidualAt = [&](const VecCoord &xEval,
										 const std::vector<Transform> &baseEval) {
				return assemble(xEval, baseEval, true, false, false);
			};

			for (Eigen::Index col = 0; col < bDofs; ++col) {
				const double eps = baseFiniteDifferenceStep(col);
				std::vector<Transform> plusBases = bases;
				std::vector<Transform> minusBases = bases;
				perturbBase(plusBases, col, eps);
				perturbBase(minusBases, col, -eps);
				const AssemblyResult plus = qResidualAt(x, plusBases);
				const AssemblyResult minus = qResidualAt(x, minusBases);
				if (plus.force.size() == qDofs && minus.force.size() == qDofs)
					result.qBaseTangent.col(col).noalias() = (plus.force - minus.force) / (2.0 * eps);

				const Eigen::VectorXd plusBaseForce = finiteDifferenceBaseForce(x, plusBases);
				const Eigen::VectorXd minusBaseForce = finiteDifferenceBaseForce(x, minusBases);
				if (plusBaseForce.size() == bDofs && minusBaseForce.size() == bDofs)
					result.baseTangent.col(col).noalias() = (plusBaseForce - minusBaseForce) / (2.0 * eps);
			}
			result.baseQTangent = result.qBaseTangent.transpose();
		}

		void addLocalTangentToBlocks(TangentBlocks &blocks,
									 const StripAssemblyContext &context,
									 const MatXd &Klocal) const
	{
		if (Klocal.rows() != context.m || Klocal.cols() != context.m)
			return;
		const Eigen::Index p = context.m / 2;
		if (p <= 0 || 2 * p != context.m)
			return;
		blocks.self[context.leftRod].topLeftCorner(p, p).noalias() += Klocal.block(0, 0, p, p);
		blocks.self[context.rightRod].topLeftCorner(p, p).noalias() += Klocal.block(p, p, p, p);
		blocks.crossLR[context.strip].topLeftCorner(p, p).noalias() += Klocal.block(0, p, p, p);
		blocks.crossRL[context.strip].topLeftCorner(p, p).noalias() += Klocal.block(p, 0, p, p);
	}

	void addCompactForce(AssemblyResult &result,
						 const double weight,
						 const StripAssemblyContext &context,
						 const Cache &cache) const
	{
		const Eigen::Index p = cache.compactRows;
		const Eigen::Index r = rodDofCount();
		const Eigen::VectorXd fLocal = weight * cache.Bpcs.transpose() * cache.S;
		const Eigen::Index leftBase = static_cast<Eigen::Index>(context.leftRod) * r;
		const Eigen::Index rightBase = static_cast<Eigen::Index>(context.rightRod) * r;
		for (Eigen::Index i = 0; i < p; ++i) {
			result.force[leftBase + i] += fLocal[i];
			result.force[rightBase + i] += fLocal[p + i];
		}
	}

	void addCompactTangentToBlocks(TangentBlocks &blocks,
								   const StripAssemblyContext &context,
								   const MatXd &Klocal,
								   const Eigen::Index prefixRows) const
	{
		if (Klocal.rows() != 2 * prefixRows || Klocal.cols() != 2 * prefixRows)
			return;
		blocks.self[context.leftRod].topLeftCorner(prefixRows, prefixRows).noalias() +=
				Klocal.block(0, 0, prefixRows, prefixRows);
		blocks.self[context.rightRod].topLeftCorner(prefixRows, prefixRows).noalias() +=
				Klocal.block(prefixRows, prefixRows, prefixRows, prefixRows);
		blocks.crossLR[context.strip].topLeftCorner(prefixRows, prefixRows).noalias() +=
				Klocal.block(0, prefixRows, prefixRows, prefixRows);
		blocks.crossRL[context.strip].topLeftCorner(prefixRows, prefixRows).noalias() +=
				Klocal.block(prefixRows, 0, prefixRows, prefixRows);
	}

	void addCompactTangentToDense(MatXd &K,
								  const StripAssemblyContext &context,
								  const MatXd &Klocal,
								  const Eigen::Index prefixRows) const
	{
		const Eigen::Index r = rodDofCount();
		const Eigen::Index leftBase = static_cast<Eigen::Index>(context.leftRod) * r;
		const Eigen::Index rightBase = static_cast<Eigen::Index>(context.rightRod) * r;
		K.block(leftBase, leftBase, prefixRows, prefixRows).noalias() +=
				Klocal.block(0, 0, prefixRows, prefixRows);
		K.block(rightBase, rightBase, prefixRows, prefixRows).noalias() +=
				Klocal.block(prefixRows, prefixRows, prefixRows, prefixRows);
		K.block(leftBase, rightBase, prefixRows, prefixRows).noalias() +=
				Klocal.block(0, prefixRows, prefixRows, prefixRows);
		K.block(rightBase, leftBase, prefixRows, prefixRows).noalias() +=
				Klocal.block(prefixRows, 0, prefixRows, prefixRows);
	}

	void addCompactMaterialTangentToBlocks(TangentBlocks &blocks,
										   const StripAssemblyContext &context,
										   const Cache &cache,
										   const double weight) const
	{
		const Eigen::Index p = cache.compactRows;
		const MatXd Klocal = weight * cache.Bpcs.transpose() * cache.materialH * cache.Bpcs;
		blocks.self[context.leftRod].topLeftCorner(p, p).noalias() += Klocal.block(0, 0, p, p);
		blocks.self[context.rightRod].topLeftCorner(p, p).noalias() += Klocal.block(p, p, p, p);
		blocks.crossLR[context.strip].topLeftCorner(p, p).noalias() += Klocal.block(0, p, p, p);
		blocks.crossRL[context.strip].topLeftCorner(p, p).noalias() += Klocal.block(p, 0, p, p);
	}

	void addCompactForceAndTangentToBlocks(AssemblyResult &result,
										   const double weight,
										   const StripAssemblyContext &context,
										   const Cache &cache) const
	{
		addCompactForce(result, weight, context, cache);
		addCompactMaterialTangentToBlocks(*result.tangentBlocks, context, cache, weight);
	}

	MatXd compactMaterialTangentDense(const Cache &cache, const double weight) const
	{
		return weight * cache.Bpcs.transpose() * cache.materialH * cache.Bpcs;
	}

	void addForceAndTangent(AssemblyResult &result,
							const double weight,
							const StripAssemblyContext &context,
							const Cache &cache) const
	{
		if (cache.compactRows > 0 && result.tangentBlocks) {
			addCompactForceAndTangentToBlocks(result, weight, context, cache);
			return;
		}
		if (cache.compactRows > 0) {
			addCompactForce(result, weight, context, cache);
			addCompactTangentToDense(result.tangent, context,
					compactMaterialTangentDense(cache, weight), cache.compactRows);
			return;
		}
		addForceOnly(result, weight, context.active, cache);
		const MatXd Klocal = weight * cache.Bpcs.transpose() * cache.materialH * cache.Bpcs;
		if (result.tangentBlocks) {
			addLocalTangentToBlocks(*result.tangentBlocks, context, Klocal);
			return;
		}
		for (Eigen::Index i = 0; i < Klocal.rows(); ++i)
			for (Eigen::Index j = 0; j < Klocal.cols(); ++j)
				result.tangent(context.active[static_cast<std::size_t>(i)],
								 context.active[static_cast<std::size_t>(j)]) += Klocal(i, j);
	}
