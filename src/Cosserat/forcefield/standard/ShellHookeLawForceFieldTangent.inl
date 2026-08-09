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

	std::size_t basePairIndex(const unsigned int qRod, const unsigned int baseRod) const
	{
		return static_cast<std::size_t>(qRod) * nRods + baseRod;
	}

	MatXd &ensureQBaseTangentBlock(BaseTangentBlocks &blocks,
										 const unsigned int qRod,
										 const unsigned int baseRod) const
	{
		MatXd &block = blocks.qBase[basePairIndex(qRod, baseRod)];
		if (block.rows() != rodDofCount() || block.cols() != 6)
			block = MatXd::Zero(rodDofCount(), 6);
		return block;
	}

	void addLocalBaseTangentBlocks(BaseTangentBlocks &blocks,
									 const StripAssemblyContext &context,
									 const ShellState &state,
									 const MatXd &Kbb,
									 const MatXd &Kqb,
									 const Eigen::Index p) const
	{
		const auto addBase = [&](const unsigned int rowRod, const unsigned int colRod,
								 const Eigen::Ref<const MatXd> block) {
			const std::size_t index = basePairIndex(rowRod, colRod);
			blocks.base[index].noalias() += block;
			blocks.baseUsed[index] = true;
		};
		addBase(state.leftRod, state.leftRod, Kbb.block(0, 0, 6, 6));
		addBase(state.leftRod, state.rightRod, Kbb.block(0, 6, 6, 6));
		addBase(state.rightRod, state.leftRod, Kbb.block(6, 0, 6, 6));
		addBase(state.rightRod, state.rightRod, Kbb.block(6, 6, 6, 6));

		ensureQBaseTangentBlock(blocks, context.leftRod, state.leftRod).topRows(p).noalias()
			+= Kqb.block(0, 0, p, 6);
		ensureQBaseTangentBlock(blocks, context.leftRod, state.rightRod).topRows(p).noalias()
			+= Kqb.block(0, 6, p, 6);
		ensureQBaseTangentBlock(blocks, context.rightRod, state.leftRod).topRows(p).noalias()
			+= Kqb.block(p, 0, p, 6);
		ensureQBaseTangentBlock(blocks, context.rightRod, state.rightRod).topRows(p).noalias()
			+= Kqb.block(p, 6, p, 6);
	}

	void mergeBaseTangentBlocks(AssemblyResult &result, const BaseTangentBlocks &blocks) const
	{
		const Eigen::Index r = rodDofCount();
		for (unsigned int qRod = 0; qRod < nRods; ++qRod) {
			for (unsigned int baseRod = 0; baseRod < nRods; ++baseRod) {
				const std::size_t index = basePairIndex(qRod, baseRod);
				const MatXd &qb = blocks.qBase[index];
				if (qb.size() != 0) {
					const Eigen::Index qOffset = static_cast<Eigen::Index>(qRod) * r;
					const Eigen::Index bOffset = static_cast<Eigen::Index>(baseRod) * 6;
					result.qBaseTangent.block(qOffset, bOffset, r, 6).noalias() += qb;
					result.baseQTangent.block(bOffset, qOffset, 6, r).noalias() += qb.transpose();
				}
				if (blocks.baseUsed[index]) {
					const Eigen::Index row = static_cast<Eigen::Index>(qRod) * 6;
					const Eigen::Index col = static_cast<Eigen::Index>(baseRod) * 6;
					result.baseTangent.block(row, col, 6, 6).noalias() += blocks.base[index];
				}
			}
		}
	}

		void addBaseForceOnly(AssemblyResult &result,
							  const GaussPoint &gp,
							  const StripAssemblyContext &context,
							  const ShellState &state,
							  const std::vector<Transform> &bases,
							  const Vec12d &S) const
	{
		SOFA_UNUSED(context);
		if (!result.hasBaseTerms)
			return;
		const Mat12x Bbase = jacobianXiBaseAnalytic(gp, state, bases);
		const Eigen::VectorXd fBase = gp.weight * Bbase.transpose() * S;
		addBaseVector(result, state.leftRod, fBase.segment(0, 6));
		addBaseVector(result, state.rightRod, fBase.segment(6, 6));
	}

		void addBaseForceAndTangent(AssemblyResult &result,
									const GaussPoint &gp,
									const StripAssemblyContext &context,
									const Cache &cache,
									const ShellState &state,
									const std::vector<Transform> &bases,
									const Mat12d &materialH) const
	{
		if (!result.hasBaseTerms)
			return;
		const Mat12x Bbase = jacobianXiBaseAnalytic(gp, state, bases);
		const Eigen::VectorXd fBase = gp.weight * Bbase.transpose() * cache.S;
		addBaseVector(result, state.leftRod, fBase.segment(0, 6));
		addBaseVector(result, state.rightRod, fBase.segment(6, 6));

		if (!result.baseTangentBlocks
			&& (result.baseTangent.size() == 0 || result.qBaseTangent.size() == 0
				|| result.baseQTangent.size() == 0))
			return;

		const Mat12x HBbase = materialH * Bbase;
		const MatXd Kbb = gp.weight * Bbase.transpose() * HBbase;
		addBaseMatrixBlock(result.baseTangent, state.leftRod, state.leftRod, Kbb.block(0, 0, 6, 6));
		addBaseMatrixBlock(result.baseTangent, state.leftRod, state.rightRod, Kbb.block(0, 6, 6, 6));
		addBaseMatrixBlock(result.baseTangent, state.rightRod, state.leftRod, Kbb.block(6, 0, 6, 6));
		addBaseMatrixBlock(result.baseTangent, state.rightRod, state.rightRod, Kbb.block(6, 6, 6, 6));

		const Eigen::Index p = cache.compactRows;
		if (p <= 0 || cache.Bpcs.cols() != 2 * p)
			return;
		const MatXd Kqb = gp.weight * cache.Bpcs.transpose() * HBbase;
		if (result.baseTangentBlocks) {
			addLocalBaseTangentBlocks(
				*result.baseTangentBlocks, context, state, Kbb, Kqb, p);
			return;
		}
		addQBaseMatrixBlock(result.qBaseTangent, context.leftRod, state.leftRod, p, Kqb.block(0, 0, p, 6));
		addQBaseMatrixBlock(result.qBaseTangent, context.leftRod, state.rightRod, p, Kqb.block(0, 6, p, 6));
		addQBaseMatrixBlock(result.qBaseTangent, context.rightRod, state.leftRod, p, Kqb.block(p, 0, p, 6));
		addQBaseMatrixBlock(result.qBaseTangent, context.rightRod, state.rightRod, p, Kqb.block(p, 6, p, 6));

		addBaseQMatrixBlock(result.baseQTangent, state.leftRod, context.leftRod, p, Kqb.block(0, 0, p, 6).transpose());
		addBaseQMatrixBlock(result.baseQTangent, state.rightRod, context.leftRod, p, Kqb.block(0, 6, p, 6).transpose());
		addBaseQMatrixBlock(result.baseQTangent, state.leftRod, context.rightRod, p, Kqb.block(p, 0, p, 6).transpose());
		addBaseQMatrixBlock(result.baseQTangent, state.rightRod, context.rightRod, p, Kqb.block(p, 6, p, 6).transpose());
		}

		// The base coordinates are world translations and world rotations about
		// each base centre. Convert them to body endpoint twists analytically.
		Mat12x jacobianXiBaseAnalytic(const GaussPoint &gp,
										  const ShellState &state,
										  const std::vector<Transform> &bases) const
		{
			Mat12x B = Mat12x::Zero(12, 12);
			if (state.leftRod >= bases.size() || state.rightRod >= bases.size()
					|| state.h <= 0.0)
				return B;
			const Mat3d R0 = state.left.g.R;
			const Mat3d R1 = state.right.g.R;
			const Vec3d r0 = state.left.g.r;
			const Vec3d r1 = state.right.g.r;

			Mat6d endpoint0 = Mat6d::Zero();
			Mat6d endpoint1 = Mat6d::Zero();
			endpoint0.template block<3, 3>(3, 0) = R0.transpose();
			endpoint0.template block<3, 3>(0, 3) = R0.transpose();
			endpoint0.template block<3, 3>(3, 3) =
				-R0.transpose() * Cosserat::shell::hat3(r0 - bases[state.leftRod].r);
			endpoint1.template block<3, 3>(3, 0) = R1.transpose();
			endpoint1.template block<3, 3>(0, 3) = R1.transpose();
			endpoint1.template block<3, 3>(3, 3) =
				-R1.transpose() * Cosserat::shell::hat3(r1 - bases[state.rightRod].r);

			Mat6x dRelative(6, 12);
			dRelative.leftCols(6) = -state.relativeInverseAdjoint * endpoint0;
			dRelative.rightCols(6) = endpoint1;
			const Mat6x dTransverseLog = state.logJacobianInverse * dRelative;
			const Mat6x dTransverseLogX = -state.logJacobianInverse
				* (state.logJacobianDerivative * dTransverseLog
				   + state.relativeAdjointDerivative * dTransverseLog);
			B.topRows(6) = state.geodesicAdjointDerivative * dTransverseLog
				+ state.geodesicJacobianDerivative * (state.lambda * dTransverseLog)
				+ state.geodesicJacobian * (state.lambda * dTransverseLogX);
			B.bottomRows(6) = dTransverseLog;
			return gp.parameterToMaterial * B;
		}

	void addCompactForce(AssemblyResult &result,
							 const double weight,
							 const StripAssemblyContext &context,
							 const Cache &cache) const
	{
		const Eigen::Index p = cache.compactRows;
		const Eigen::Index r = rodDofCount();
		const Eigen::Index leftBase = static_cast<Eigen::Index>(context.leftRod) * r;
		const Eigen::Index rightBase = static_cast<Eigen::Index>(context.rightRod) * r;
		result.force.segment(leftBase, p).noalias() +=
			weight * cache.Bpcs.leftCols(p).transpose() * cache.S;
		result.force.segment(rightBase, p).noalias() +=
			weight * cache.Bpcs.rightCols(p).transpose() * cache.S;
	}

	void addCompactMaterialTangentToBlocks(TangentBlocks &blocks,
											   const StripAssemblyContext &context,
											   const Cache &cache,
											   const double weight) const
	{
		const Eigen::Index p = cache.compactRows;
		ensureTangentBlock(blocks.self[context.leftRod]);
		ensureTangentBlock(blocks.self[context.rightRod]);
		ensureTangentBlock(blocks.crossLR[context.strip]);
		const Mat12x HB = cache.materialH * cache.Bpcs;
		const auto Bleft = cache.Bpcs.leftCols(p);
		const auto Bright = cache.Bpcs.rightCols(p);
		const auto HBleft = HB.leftCols(p);
		const auto HBright = HB.rightCols(p);
		blocks.self[context.leftRod].topLeftCorner(p, p).noalias() +=
			weight * Bleft.transpose() * HBleft;
		blocks.self[context.rightRod].topLeftCorner(p, p).noalias() +=
			weight * Bright.transpose() * HBright;
		const MatXd cross = weight * Bleft.transpose() * HBright;
		blocks.crossLR[context.strip].topLeftCorner(p, p).noalias() += cross;
	}

	void addCompactForceAndTangentToBlocks(AssemblyResult &result,
										   const double weight,
										   const StripAssemblyContext &context,
										   const Cache &cache) const
	{
		addCompactForce(result, weight, context, cache);
		addCompactMaterialTangentToBlocks(*result.tangentBlocks, context, cache, weight);
	}

	void addForceAndTangent(AssemblyResult &result,
							const double weight,
							const StripAssemblyContext &context,
							const Cache &cache) const
	{
		if (cache.compactRows > 0 && result.tangentBlocks)
			addCompactForceAndTangentToBlocks(result, weight, context, cache);
	}
