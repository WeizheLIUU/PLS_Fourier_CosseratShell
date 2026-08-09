	bool shouldUseParallelAssembly() const
	{
		return parallelAssembly
			&& gaussPoints.size() >= static_cast<std::size_t>(parallelAssemblyMinGaussPoints)
			&& assemblyThreadCount() > 1;
	}

	unsigned int assemblyThreadCount() const
	{
		const unsigned int hardware = std::max(1u, std::thread::hardware_concurrency());
		const unsigned int autoThreads = hardware;
		const unsigned int requested = parallelAssemblyThreads == 0
										   ? autoThreads
										   : parallelAssemblyThreads;
		return std::max(1u, std::min<unsigned int>(requested, static_cast<unsigned int>(gaussPoints.size())));
	}

	template<typename SectionStrains>
	VelocityContext buildVelocityContext(const SectionStrains &q,
									 const Eigen::VectorXd &qdot) const
	{
		VelocityContext context;
		context.rodVelocities.resize(nRods);
		for (unsigned int rod = 0; rod < nRods; ++rod)
			context.rodVelocities[rod] = rodSegment(qdot, rod);

		if (includeZDot && firstRodTraceCache.size() == nRods) {
			context.rodMotion.resize(nRods);
			for (unsigned int rod = 0; rod < nRods; ++rod)
				context.rodMotion[rod] = buildRodMotionTrace(
					q, context.rodVelocities[rod], rod, firstRodTraceCache[rod]);
			context.hasMotionTrace = true;
		}
		return context;
	}

	ForceTerms makeEmptyForceTerms() const
	{
		const Eigen::Index n = static_cast<Eigen::Index>(qSize());
		return {Eigen::VectorXd::Zero(n), Eigen::VectorXd::Zero(n)};
	}

	template<typename SectionStrains>
	void addForceTermsRange(ForceTerms &result,
							const SectionStrains &q,
							const StartPoses &starts,
							const std::vector<StripAssemblyContext> &stripContexts,
							const VelocityContext *velocityContext,
							const Vec3d *spatialGravity,
							const Mat6d &M6,
							const std::size_t begin,
							const std::size_t end) const
	{
		const bool hasConvective = velocityContext && (includeZDot || includeAd);
		for (std::size_t gpIndex = begin; gpIndex < end; ++gpIndex) {
			const auto &gp = gaussPoints[gpIndex];
			const auto [left, right] = stripPair(gp.strip);
			const StripAssemblyContext &context = stripContexts[gp.strip];
			if (!context.firstCompactLeft || !context.firstCompactRight)
				continue;
			const MatX6d &z0 = zetaRodAtGauss(q, left, gp, *context.firstCompactLeft);
			const MatX6d &z1 = zetaRodAtGauss(q, right, gp, *context.firstCompactRight);
			const TransverseOperators baseOps = transverseOperatorsAt(q, starts, gp);

			const Eigen::Index r = rodDofCount();
			const Eigen::Index p = static_cast<Eigen::Index>(6 * (gp.section + 1));
			const bool directional = hasConvective && includeZDot
				&& velocityContext->hasMotionTrace;
			if (hasConvective && (!includeZDot || directional)) {
				const auto &qdotLeft = velocityContext->rodVelocities[left];
				const auto &qdotRight = velocityContext->rodVelocities[right];
				Vec6d etaLeft;
				Vec6d etaRight;
				if (directional) {
					etaLeft = velocityContext->rodMotion[left].gaussVelocity[gp.axialPoint];
					etaRight = velocityContext->rodMotion[right].gaussVelocity[gp.axialPoint];
				} else {
					etaLeft.noalias() = z0.topRows(p).transpose() * qdotLeft.head(p);
					etaRight.noalias() = z1.topRows(p).transpose() * qdotRight.head(p);
				}
				Vec6d transverseAcceleration = Vec6d::Zero();
				if (directional) {
					const Vec6d zetaDot = baseOps.Jinv
						* (etaRight - baseOps.Aminus * etaLeft);
					transverseAcceleration = transverseOperatorDotVelocity(
						baseOps, transverseLogAtCached(q, starts, gp), zetaDot,
						etaLeft, etaRight);
				}
				const Vec6d eta = baseOps.left * etaLeft + baseOps.right * etaRight;
				Vec6d generalized = Vec6d::Zero();
				if (includeZDot) {
					const Vec6d aLeft = velocityContext->rodMotion[left]
						.gaussZetaAcceleration[gp.axialPoint];
					const Vec6d aRight = velocityContext->rodMotion[right]
						.gaussZetaAcceleration[gp.axialPoint];
					const Vec6d aZ = transverseAcceleration + baseOps.left * aLeft
						+ baseOps.right * aRight;
					generalized.noalias() += M6 * aZ;
				}
				if (includeAd)
					generalized.noalias() -= adSE3(eta).transpose() * (M6 * eta);
				result.convective.segment(static_cast<Eigen::Index>(left) * r, p).noalias()
					+= gp.weight * (z0.topRows(p) * (baseOps.left.transpose() * generalized));
				result.convective.segment(static_cast<Eigen::Index>(right) * r, p).noalias()
					+= gp.weight * (z1.topRows(p) * (baseOps.right.transpose() * generalized));
			}

			if (spatialGravity) {
				const Transform pose = shellPose(q, starts, gp);
				Vec6d bodyAcceleration = Vec6d::Zero();
				bodyAcceleration.template segment<3>(3) = pose.R.transpose() * (*spatialGravity);
				const Vec6d bodyWrench = M6 * bodyAcceleration;
				result.gravity.segment(static_cast<Eigen::Index>(left) * r, p).noalias()
					+= gp.weight * (z0.topRows(p) * (baseOps.left.transpose() * bodyWrench));
				result.gravity.segment(static_cast<Eigen::Index>(right) * r, p).noalias()
					+= gp.weight * (z1.topRows(p) * (baseOps.right.transpose() * bodyWrench));
			}
		}
	}

	template<typename SectionStrains>
	ForceTerms assembleForceTerms(const SectionStrains &q,
								 const StartPoses &starts,
								 const std::vector<StripAssemblyContext> &stripContexts,
								 const VelocityContext *velocityContext,
								 const Vec3d *spatialGravity,
								 const Mat6d &M6) const
	{
		if (!shouldUseParallelAssembly()) {
			ForceTerms result = makeEmptyForceTerms();
			addForceTermsRange(result, q, starts, stripContexts, velocityContext,
				spatialGravity, M6, 0, gaussPoints.size());
			return result;
		}

		const unsigned int threadCount = assemblyThreadCount();
		const std::size_t n = gaussPoints.size();
		const std::size_t chunkSize = (n + threadCount - 1) / threadCount;
		std::vector<std::future<ForceTerms>> futures;
		futures.reserve(threadCount);
		for (std::size_t begin = 0; begin < n; begin += chunkSize) {
			const std::size_t end = std::min(n, begin + chunkSize);
			futures.emplace_back(std::async(
				std::launch::async,
				[this, &q, &starts, &stripContexts, velocityContext, spatialGravity, &M6, begin, end]() {
					ForceTerms local = makeEmptyForceTerms();
					addForceTermsRange(local, q, starts, stripContexts, velocityContext,
						spatialGravity, M6, begin, end);
					return local;
				}));
		}
		ForceTerms result = makeEmptyForceTerms();
		for (auto &future : futures) {
			ForceTerms local = future.get();
			result.convective.noalias() += local.convective;
			result.gravity.noalias() += local.gravity;
		}
		return result;
	}

	Eigen::VectorXd assembleConsistentGravity(const VecCoord &x, const Vec3d &spatialGravity)
	{
		Eigen::VectorXd result = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(qSize()));
		if (x.size() != stateEntryCount() || spatialGravity.squaredNorm() == 0.0)
			return result;
		const auto q = toSectionStrains(x, nRods, nSections);
		const StartPoses starts = rodStartPoses(q, rodBases, rodXNodes);
		prepareTransverseCache(x, q, starts);
		const auto &stripContexts = stripContextsCached(x, q);
		return assembleForceTerms(q, starts, stripContexts, nullptr,
			&spatialGravity, areaInertiaMatrix()).gravity;
	}

	double consistentGravityPotential(const VecCoord &x, const Vec3d &spatialGravity) const
	{
		if (x.size() != stateEntryCount() || spatialGravity.squaredNorm() == 0.0)
			return 0.0;
		const auto q = toSectionStrains(x, nRods, nSections);
		const StartPoses starts = rodStartPoses(q, rodBases, rodXNodes);
		const double areaMass = areaInertiaDiagonal()[3];
		double potential = 0.0;
		for (const auto &gp : gaussPoints)
			potential -= gp.weight * areaMass * spatialGravity.dot(shellPose(q, starts, gp).r);
		return potential;
	}

	MatXd makeEmptyMassMatrix() const
	{
		const Eigen::Index n = static_cast<Eigen::Index>(qSize());
		return MatXd::Zero(n, n);
	}

	MassBlocks makeEmptyMassBlocks() const
	{
		const Eigen::Index r = rodDofCount();
		MassBlocks blocks;
		blocks.self.reserve(nRods);
		for (unsigned int rod = 0; rod < nRods; ++rod)
			blocks.self.emplace_back(MatXd::Zero(r, r));
		blocks.cross.reserve(stripCount());
		for (unsigned int strip = 0; strip < stripCount(); ++strip)
			blocks.cross.emplace_back(MatXd::Zero(r, r));
		return blocks;
	}

	template<typename SectionStrains>
	void addMassBlockRange(MassBlocks &blocks,
								 const SectionStrains &q,
								 const StartPoses &starts,
								 const std::vector<StripAssemblyContext> &stripContexts,
								 const Vec6d &massDiag,
								 const std::size_t begin,
								 const std::size_t end) const
	{
		for (std::size_t gpIndex = begin; gpIndex < end; ++gpIndex) {
			const auto &gp = gaussPoints[gpIndex];
			const auto [left, right] = stripPair(gp.strip);
			const StripAssemblyContext &context = stripContexts[gp.strip];
			if (!context.firstCompactLeft || !context.firstCompactRight)
				continue;
			const MatX6d &z0 = zetaRodAtGauss(q, left, gp, *context.firstCompactLeft);
			const MatX6d &z1 = zetaRodAtGauss(q, right, gp, *context.firstCompactRight);
			const TransverseOperators ops = transverseOperatorsAt(q, starts, gp);
			const Eigen::Index p = static_cast<Eigen::Index>(6 * (gp.section + 1));
			MatX6d zLeft = z0.topRows(p) * ops.left.transpose();
			MatX6d zRight = z1.topRows(p) * ops.right.transpose();
			MatX6d wLeft = zLeft;
			MatX6d wRight = zRight;
			for (int c = 0; c < 6; ++c) {
				const double scale = gp.weight * massDiag[c];
				wLeft.col(c) *= scale;
				wRight.col(c) *= scale;
			}
			blocks.self[left].topLeftCorner(p, p).noalias() += zLeft * wLeft.transpose();
			blocks.self[right].topLeftCorner(p, p).noalias() += zRight * wRight.transpose();
			blocks.cross[gp.strip].topLeftCorner(p, p).noalias() += zLeft * wRight.transpose();
		}
	}

	template<typename SectionStrains>
	MassBlocks assembleMassBlocksParallel(const SectionStrains &q,
														  const StartPoses &starts,
														  const std::vector<StripAssemblyContext> &stripContexts,
													  const Vec6d &massDiag) const
	{
		const unsigned int threadCount = assemblyThreadCount();
		const std::size_t n = gaussPoints.size();
		const std::size_t chunkSize = (n + threadCount - 1) / threadCount;
		std::vector<std::future<MassBlocks>> futures;
		futures.reserve(threadCount);

		for (std::size_t begin = 0; begin < n; begin += chunkSize) {
			const std::size_t end = std::min(n, begin + chunkSize);
			futures.emplace_back(std::async(std::launch::async,
												[this, &q, &starts, &stripContexts, &massDiag, begin, end]() {
													MassBlocks local = makeEmptyMassBlocks();
													addMassBlockRange(local, q, starts, stripContexts, massDiag, begin, end);
												return local;
											}));
		}

		MassBlocks blocks = makeEmptyMassBlocks();
		for (auto &future : futures) {
			MassBlocks local = future.get();
			for (unsigned int rod = 0; rod < nRods; ++rod)
				blocks.self[rod].noalias() += local.self[rod];
			for (unsigned int strip = 0; strip < stripCount(); ++strip)
				blocks.cross[strip].noalias() += local.cross[strip];
		}
		return blocks;
	}

	void symmetrizeMassBlocks(MassBlocks &blocks) const
	{
		for (auto &selfBlock : blocks.self)
			selfBlock = (0.5 * (selfBlock + selfBlock.transpose())).eval();
	}

	MassBlocks assembleProjectedMassBlocks(const VecCoord &x)
	{
		MassBlocks blocks = makeEmptyMassBlocks();
		if (x.size() != stateEntryCount() || nRods < 2 || stripCount() == 0)
			return blocks;

		const Vec6d massDiag = areaInertiaDiagonal();
		const auto q = toSectionStrains(x, nRods, nSections);
		const StartPoses starts = rodStartPoses(q, rodBases, rodXNodes);
		prepareTransverseCache(x, q, starts);
		const auto &stripContexts = stripContextsCached(x, q);
		if (shouldUseParallelAssembly())
			blocks = assembleMassBlocksParallel(q, starts, stripContexts, massDiag);
		else
			addMassBlockRange(blocks, q, starts, stripContexts, massDiag, 0, gaussPoints.size());
		symmetrizeMassBlocks(blocks);
		return blocks;
	}

	const MassBlocks &assembleFullMassBlocksCached(const VecCoord &x)
	{
		if (!massBlocksCacheValid || !Cosserat::shell::sameVec6Coordinates(massBlocksCacheX, x)) {
			massBlocksCache = assembleProjectedMassBlocks(x);
			massBlocksCacheX = x;
			massBlocksCacheValid = true;
		}
		return massBlocksCache;
	}

	MatXd denseMassFromBlocks(const MassBlocks &blocks) const
	{
		const Eigen::Index r = rodDofCount();
		MatXd M = makeEmptyMassMatrix();
		for (unsigned int rod = 0; rod < nRods && rod < blocks.self.size(); ++rod) {
			const Eigen::Index base = static_cast<Eigen::Index>(rod) * r;
			M.block(base, base, r, r).noalias() += blocks.self[rod];
		}
		for (unsigned int strip = 0; strip < stripCount() && strip < blocks.cross.size(); ++strip) {
			const auto [left, right] = stripPair(strip);
			const Eigen::Index leftBase = static_cast<Eigen::Index>(left) * r;
			const Eigen::Index rightBase = static_cast<Eigen::Index>(right) * r;
			if (left == right) {
				M.block(leftBase, leftBase, r, r).noalias() += blocks.cross[strip];
				M.block(leftBase, leftBase, r, r).noalias() += blocks.cross[strip].transpose();
			} else {
				M.block(leftBase, rightBase, r, r).noalias() += blocks.cross[strip];
				M.block(rightBase, leftBase, r, r).noalias() += blocks.cross[strip].transpose();
			}
		}
		return M;
	}

	Eigen::VectorXd multiplyMassBlocks(const MassBlocks &blocks, const Eigen::VectorXd &v) const
	{
		const Eigen::Index r = rodDofCount();
		Eigen::VectorXd out = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(qSize()));
		for (unsigned int rod = 0; rod < nRods && rod < blocks.self.size(); ++rod) {
			const Eigen::Index base = static_cast<Eigen::Index>(rod) * r;
			out.segment(base, r).noalias() += blocks.self[rod] * v.segment(base, r);
		}
		for (unsigned int strip = 0; strip < stripCount() && strip < blocks.cross.size(); ++strip) {
			const auto [left, right] = stripPair(strip);
			const Eigen::Index leftBase = static_cast<Eigen::Index>(left) * r;
			const Eigen::Index rightBase = static_cast<Eigen::Index>(right) * r;
			if (left == right) {
				out.segment(leftBase, r).noalias() += blocks.cross[strip] * v.segment(leftBase, r);
				out.segment(leftBase, r).noalias() += blocks.cross[strip].transpose() * v.segment(leftBase, r);
			} else {
				out.segment(leftBase, r).noalias() += blocks.cross[strip] * v.segment(rightBase, r);
				out.segment(rightBase, r).noalias() += blocks.cross[strip].transpose() * v.segment(leftBase, r);
			}
		}
		return out;
	}

	void addMassBlocksToMatrix(sofa::linearalgebra::BaseMatrix *matrix,
							   const unsigned int offset,
							   const double mFact,
							   const MassBlocks &blocks) const
	{
		const Eigen::Index r = rodDofCount();
		const unsigned int ur = static_cast<unsigned int>(r);
		for (unsigned int rod = 0; rod < nRods && rod < blocks.self.size(); ++rod) {
			const unsigned int base = offset + rod * ur;
			addDenseBlock(matrix, base, base, mFact, blocks.self[rod]);
		}
		for (unsigned int strip = 0; strip < stripCount() && strip < blocks.cross.size(); ++strip) {
			const auto [left, right] = stripPair(strip);
			const unsigned int leftBase = offset + left * ur;
			const unsigned int rightBase = offset + right * ur;
			if (left == right) {
				addDenseBlock(matrix, leftBase, leftBase, mFact, blocks.cross[strip]);
				addDenseBlock(matrix, leftBase, leftBase, mFact, blocks.cross[strip].transpose());
			} else {
				addDenseBlock(matrix, leftBase, rightBase, mFact, blocks.cross[strip]);
				addDenseBlock(matrix, rightBase, leftBase, mFact, blocks.cross[strip].transpose());
			}
		}
	}

	Mat6d baseVelocityJacobian(const Transform &base, const Transform &point) const
	{
		Mat6d J = Mat6d::Zero();
		const Mat3d Rt = point.R.transpose();
		const Vec3d lever = point.r - base.r;
		J.template block<3, 3>(0, 3) = Rt;
		J.template block<3, 3>(3, 0) = Rt;
		J.template block<3, 3>(3, 3) = -Rt * hat3(lever);
		return J;
	}

	Vec6d baseVelocityJacobianDotTimesVelocity(const Transform &base,
											   const Transform &point,
											   const Vec6d &pointEta,
											   const Eigen::Ref<const Eigen::VectorXd> baseVelocity) const
	{
		Vec6d out = Vec6d::Zero();
		if (baseVelocity.size() < 6)
			return out;
		const Vec3d omegaPoint = pointEta.template segment<3>(0);
		const Vec3d vPointLocal = pointEta.template segment<3>(3);
		const Vec3d baseV = baseVelocity.template segment<3>(0);
		const Vec3d baseOmega = baseVelocity.template segment<3>(3);
		const Vec3d lever = point.r - base.r;
		const Mat3d Rt = point.R.transpose();
		const Vec3d omegaBaseLocal = Rt * baseOmega;
		const Vec3d vBaseLocal = Rt * (baseV + baseOmega.cross(lever));
		const Vec3d leverDot = point.R * vPointLocal - baseV;
		out.template segment<3>(0) = -omegaPoint.cross(omegaBaseLocal);
		out.template segment<3>(3) =
				-omegaPoint.cross(vBaseLocal) + Rt * (baseOmega.cross(leverDot));
		return out;
	}
