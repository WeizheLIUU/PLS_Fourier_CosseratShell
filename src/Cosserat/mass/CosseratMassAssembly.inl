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
	std::vector<StripVelocityContext>
	buildStripVelocityContexts(const SectionStrains &q,
							   const Eigen::VectorXd &qdot,
							   const std::vector<StripAssemblyContext> &stripContexts) const
	{
		std::vector<StripVelocityContext> contexts;
		contexts.reserve(stripCount());
		for (unsigned int strip = 0; strip < stripCount(); ++strip) {
			const auto [left, right] = stripPair(strip);
			const StripAssemblyContext &stripContext = stripContexts[strip];
				StripVelocityContext velocityContext;
				velocityContext.qdotActive = gather(qdot, stripContext.active);
				if (stripContext.firstCompactLeft && stripContext.firstCompactRight) {
					velocityContext.qdotLeft = rodSegment(qdot, left);
					velocityContext.qdotRight = rodSegment(qdot, right);
					if (includeZDot) {
						velocityContext.zetaDotLeftRodStarts = exactRecursiveKinematics ? zetaTraceExactDirectionalRod(
								q, velocityContext.qdotLeft, left, stripContext.firstCompactLeft->starts) : zetaTraceTaylor1DirectionalRod(
								q, velocityContext.qdotLeft, left, stripContext.firstCompactLeft->starts);
						velocityContext.zetaDotRightRodStarts = exactRecursiveKinematics ? zetaTraceExactDirectionalRod(
								q, velocityContext.qdotRight, right, stripContext.firstCompactRight->starts) : zetaTraceTaylor1DirectionalRod(
								q, velocityContext.qdotRight, right, stripContext.firstCompactRight->starts);
					}
				} else if (includeZDot) {
						velocityContext.zetaDotLeftStarts = zetaTraceTaylor1DirectionalLocal(
								q, velocityContext.qdotActive, left, stripContext.activePos,
								stripContext.m, stripContext.firstLeft.first);
						velocityContext.zetaDotRightStarts = zetaTraceTaylor1DirectionalLocal(
								q, velocityContext.qdotActive, right, stripContext.activePos,
								stripContext.m, stripContext.firstRight.first);
				}
				contexts.push_back(std::move(velocityContext));
			}
			return contexts;
	}

	template<typename SectionStrains>
	void addConvectiveRange(Eigen::VectorXd &result,
							const SectionStrains &q,
							const std::vector<StripAssemblyContext> &stripContexts,
							const std::vector<StripVelocityContext> &velocityContexts,
							const Mat6d &M6,
							const std::size_t begin,
							const std::size_t end) const
	{
		for (std::size_t gpIndex = begin; gpIndex < end; ++gpIndex) {
			const auto &gp = gaussPoints[gpIndex];
			const auto [left, right] = stripPair(gp.strip);
			const StripAssemblyContext &context = stripContexts[gp.strip];
			const StripVelocityContext &velocityContext = velocityContexts[gp.strip];
				if (context.firstCompactLeft && context.firstCompactRight
					&& context.firstCompactLeft->starts.size() == nSections
					&& context.firstCompactRight->starts.size() == nSections
						&& velocityContext.qdotLeft.size() == rodDofCount()
						&& velocityContext.qdotRight.size() == rodDofCount()
						&& (!includeZDot
							|| (velocityContext.zetaDotLeftRodStarts.size() == nSections
								&& velocityContext.zetaDotRightRodStarts.size() == nSections))) {
						MatX6d zLeft;
						MatX6d zRight;
						MatX6d zLeftDot;
						MatX6d zRightDot;
						if (includeZDot) {
							const ZetaDirectional z0 = zetaDirectionalRodAtGauss(
									q, velocityContext.qdotLeft, left, gp,
									context.firstCompactLeft->starts,
									velocityContext.zetaDotLeftRodStarts);
							const ZetaDirectional z1 = zetaDirectionalRodAtGauss(
									q, velocityContext.qdotRight, right, gp,
									context.firstCompactRight->starts,
									velocityContext.zetaDotRightRodStarts);
							zLeft = (1.0 - gp.lambda) * z0.zeta;
							zRight = gp.lambda * z1.zeta;
							zLeftDot = (1.0 - gp.lambda) * z0.zetaDot;
							zRightDot = gp.lambda * z1.zetaDot;
						} else {
							const ZetaFirst z0 = zetaRodAtGauss(q, left, gp, context.firstCompactLeft->starts);
							const ZetaFirst z1 = zetaRodAtGauss(q, right, gp, context.firstCompactRight->starts);
							zLeft = (1.0 - gp.lambda) * z0.zeta;
							zRight = gp.lambda * z1.zeta;
						}

						const Vec6d eta = zLeft.transpose() * velocityContext.qdotLeft
										+ zRight.transpose() * velocityContext.qdotRight;
						Vec6d generalized = Vec6d::Zero();
						if (includeZDot) {
							const Vec6d aZ = zLeftDot.transpose() * velocityContext.qdotLeft
										  + zRightDot.transpose() * velocityContext.qdotRight;
							generalized.noalias() += M6 * aZ;
						}
						if (includeAd)
							generalized.noalias() -= adSE3(eta).transpose() * (M6 * eta);

				const Eigen::Index r = rodDofCount();
				const Eigen::Index leftBase = static_cast<Eigen::Index>(left) * r;
				const Eigen::Index rightBase = static_cast<Eigen::Index>(right) * r;
				result.segment(leftBase, r).noalias() += gp.weight * (zLeft * generalized);
				result.segment(rightBase, r).noalias() += gp.weight * (zRight * generalized);
				continue;
			}
			const Eigen::VectorXd &qdotActive = velocityContext.qdotActive;

			MatX6d zeta;
			MatX6d zetaDot;
			if (includeZDot) {
				const ZetaDirectional z0 = zetaTaylor1DirectionalLocalAtGauss(
						q, qdotActive, left, gp, context.activePos,
						context.firstLeft.first, velocityContext.zetaDotLeftStarts);
				const ZetaDirectional z1 = zetaTaylor1DirectionalLocalAtGauss(
						q, qdotActive, right, gp, context.activePos,
						context.firstRight.first, velocityContext.zetaDotRightStarts);
				zeta = (1.0 - gp.lambda) * z0.zeta + gp.lambda * z1.zeta;
				zetaDot = (1.0 - gp.lambda) * z0.zetaDot + gp.lambda * z1.zetaDot;
			} else {
				const ZetaFirst z0 = zetaTaylor1LocalAtX(q, left, gp.x, context.activePos, context.m, context.firstLeft.first);
				const ZetaFirst z1 = zetaTaylor1LocalAtX(q, right, gp.x, context.activePos, context.m, context.firstRight.first);
				zeta = (1.0 - gp.lambda) * z0.zeta + gp.lambda * z1.zeta;
			}

			const Vec6d eta = zeta.transpose() * qdotActive;
			Eigen::VectorXd local = Eigen::VectorXd::Zero(context.m);
			if (includeZDot) {
				const Vec6d aZ = zetaDot.transpose() * qdotActive;
				local.noalias() += zeta * (M6 * aZ);
			}
			if (includeAd)
				local.noalias() -= zeta * (adSE3(eta).transpose() * (M6 * eta));

			local *= gp.weight;
			for (Eigen::Index i = 0; i < local.size(); ++i)
				result[context.active[static_cast<std::size_t>(i)]] += local[i];
		}
	}

	template<typename SectionStrains>
	Eigen::VectorXd assembleConvectiveParallel(const SectionStrains &q,
											   const std::vector<StripAssemblyContext> &stripContexts,
											   const std::vector<StripVelocityContext> &velocityContexts,
											   const Mat6d &M6) const
	{
		const unsigned int threadCount = assemblyThreadCount();
		const std::size_t n = gaussPoints.size();
		const std::size_t chunkSize = (n + threadCount - 1) / threadCount;
		std::vector<std::future<Eigen::VectorXd>> futures;
		futures.reserve(threadCount);

		for (std::size_t begin = 0; begin < n; begin += chunkSize) {
			const std::size_t end = std::min(n, begin + chunkSize);
			futures.emplace_back(std::async(std::launch::async,
											[this, &q, &stripContexts, &velocityContexts, &M6, begin, end]() {
												Eigen::VectorXd local = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(qSize()));
												addConvectiveRange(local, q, stripContexts, velocityContexts, M6, begin, end);
												return local;
											}));
		}

		Eigen::VectorXd result = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(qSize()));
		for (auto &future : futures)
			result.noalias() += future.get();
		return result;
	}

	template<typename SectionStrains>
	void addGravityRange(Eigen::VectorXd &result,
						 const SectionStrains &q,
						 const StartPoses &starts,
						 const std::vector<StripAssemblyContext> &stripContexts,
						 const Vec3d &spatialGravity,
						 const std::size_t begin,
						 const std::size_t end) const
	{
		const Vec6d massDiag = areaInertiaDiagonal();
		for (std::size_t gpIndex = begin; gpIndex < end; ++gpIndex) {
			const auto &gp = gaussPoints[gpIndex];
			const auto [left, right] = stripPair(gp.strip);
			const StripAssemblyContext &context = stripContexts[gp.strip];
			if (context.firstCompactLeft && context.firstCompactRight) {
				const ZetaFirst z0 = zetaRodAtGauss(q, left, gp, context.firstCompactLeft->starts);
				const ZetaFirst z1 = zetaRodAtGauss(q, right, gp, context.firstCompactRight->starts);
				const MatX6d zLeft = (1.0 - gp.lambda) * z0.zeta;
				const MatX6d zRight = gp.lambda * z1.zeta;
				const Transform pose = shellPose(q, starts, gp);
				Vec6d bodyAcceleration = Vec6d::Zero();
				bodyAcceleration.template segment<3>(3) = pose.R.transpose() * spatialGravity;
				const Vec6d bodyWrench = massDiag.asDiagonal() * bodyAcceleration;
				const Eigen::Index r = rodDofCount();
				result.segment(static_cast<Eigen::Index>(left) * r, r).noalias() += gp.weight * (zLeft * bodyWrench);
				result.segment(static_cast<Eigen::Index>(right) * r, r).noalias() += gp.weight * (zRight * bodyWrench);
				continue;
			}
			const ZetaFirst z0 = zetaTaylor1LocalAtX(
					q, left, gp.x, context.activePos, context.m, context.firstLeft.first);
			const ZetaFirst z1 = zetaTaylor1LocalAtX(
					q, right, gp.x, context.activePos, context.m, context.firstRight.first);
			const MatX6d zeta = (1.0 - gp.lambda) * z0.zeta + gp.lambda * z1.zeta;

			const Transform pose = shellPose(q, starts, gp);
			Vec6d bodyAcceleration = Vec6d::Zero();
			bodyAcceleration.template segment<3>(3) = pose.R.transpose() * spatialGravity;
			const Eigen::VectorXd local = gp.weight * (zeta * (massDiag.asDiagonal() * bodyAcceleration));
			for (Eigen::Index i = 0; i < local.size(); ++i)
				result[context.active[static_cast<std::size_t>(i)]] += local[i];
		}
	}

	template<typename SectionStrains>
	Eigen::VectorXd assembleGravityParallel(
			const SectionStrains &q,
			const StartPoses &starts,
			const std::vector<StripAssemblyContext> &stripContexts,
			const Vec3d &spatialGravity) const
	{
		const unsigned int threadCount = assemblyThreadCount();
		const std::size_t n = gaussPoints.size();
		const std::size_t chunkSize = (n + threadCount - 1) / threadCount;
		std::vector<std::future<Eigen::VectorXd>> futures;
		futures.reserve(threadCount);
		for (std::size_t begin = 0; begin < n; begin += chunkSize) {
			const std::size_t end = std::min(n, begin + chunkSize);
			futures.emplace_back(std::async(
					std::launch::async,
					[this, &q, &starts, &stripContexts, &spatialGravity, begin, end]() {
						Eigen::VectorXd local = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(qSize()));
						addGravityRange(local, q, starts, stripContexts, spatialGravity, begin, end);
						return local;
					}));
		}
		Eigen::VectorXd result = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(qSize()));
		for (auto &future : futures)
			result.noalias() += future.get();
		return result;
	}

	Eigen::VectorXd assembleConsistentGravity(const VecCoord &x, const Vec3d &spatialGravity)
	{
		Eigen::VectorXd result = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(qSize()));
		if (x.size() != stateEntryCount() || spatialGravity.squaredNorm() == 0.0)
			return result;
		const auto q = toSectionStrains(x, nRods, nSections);
		const StartPoses starts = rodStartPoses(q, rodBases, rodXNodes);
		const auto &stripContexts = stripContextsCached(x, q, false);
		if (shouldUseParallelAssembly())
			return assembleGravityParallel(q, starts, stripContexts, spatialGravity);
		addGravityRange(result, q, starts, stripContexts, spatialGravity, 0, gaussPoints.size());
		return result;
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

	template<typename SectionStrains>
	void addMassRange(MatXd &M,
					  const SectionStrains &q,
					  const std::vector<StripAssemblyContext> &stripContexts,
					  const Vec6d &massDiag,
					  const std::size_t begin,
					  const std::size_t end) const
	{
		for (std::size_t gpIndex = begin; gpIndex < end; ++gpIndex) {
			const auto &gp = gaussPoints[gpIndex];
			const auto [left, right] = stripPair(gp.strip);
			const StripAssemblyContext &context = stripContexts[gp.strip];
			const ZetaFirst z0 = zetaTaylor1LocalAtX(q, left, gp.x, context.activePos, context.m, context.firstLeft.first);
			const ZetaFirst z1 = zetaTaylor1LocalAtX(q, right, gp.x, context.activePos, context.m, context.firstRight.first);
			const MatX6d zeta = (1.0 - gp.lambda) * z0.zeta + gp.lambda * z1.zeta;

			for (Eigen::Index i = 0; i < context.m; ++i) {
				const int gi = context.active[static_cast<std::size_t>(i)];
				for (Eigen::Index j = 0; j < context.m; ++j) {
					double value = 0.0;
					for (int c = 0; c < 6; ++c)
						value += massDiag[c] * zeta(i, c) * zeta(j, c);
					M(gi, context.active[static_cast<std::size_t>(j)]) += gp.weight * value;
				}
			}
		}
	}

	template<typename SectionStrains>
	MatXd assembleMassParallel(const SectionStrains &q,
							   const std::vector<StripAssemblyContext> &stripContexts,
							   const Vec6d &massDiag) const
	{
		const unsigned int threadCount = assemblyThreadCount();
		const std::size_t n = gaussPoints.size();
		const std::size_t chunkSize = (n + threadCount - 1) / threadCount;
		std::vector<std::future<MatXd>> futures;
		futures.reserve(threadCount);

		for (std::size_t begin = 0; begin < n; begin += chunkSize) {
			const std::size_t end = std::min(n, begin + chunkSize);
			futures.emplace_back(std::async(std::launch::async,
											[this, &q, &stripContexts, &massDiag, begin, end]() {
												MatXd local = makeEmptyMassMatrix();
												addMassRange(local, q, stripContexts, massDiag, begin, end);
												return local;
											}));
		}

		MatXd M = makeEmptyMassMatrix();
		for (auto &future : futures)
			M.noalias() += future.get();
		return M;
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
								 const std::vector<StripAssemblyContext> &stripContexts,
								 const Vec6d &massDiag,
								 const std::size_t begin,
								 const std::size_t end) const
	{
		const Eigen::Index r = rodDofCount();
		for (std::size_t gpIndex = begin; gpIndex < end; ++gpIndex) {
			const auto &gp = gaussPoints[gpIndex];
			const auto [left, right] = stripPair(gp.strip);
			const StripAssemblyContext &context = stripContexts[gp.strip];
			if (context.firstCompactLeft && context.firstCompactRight) {
				const ZetaFirst z0 = zetaRodAtGauss(q, left, gp, context.firstCompactLeft->starts);
				const ZetaFirst z1 = zetaRodAtGauss(q, right, gp, context.firstCompactRight->starts);
				MatX6d zLeft = (1.0 - gp.lambda) * z0.zeta;
				MatX6d zRight = gp.lambda * z1.zeta;
				MatX6d wLeft = zLeft;
				MatX6d wRight = zRight;
				for (int c = 0; c < 6; ++c) {
					const double scale = gp.weight * massDiag[c];
					wLeft.col(c) *= scale;
					wRight.col(c) *= scale;
				}
				blocks.self[left].noalias() += zLeft * wLeft.transpose();
				blocks.self[right].noalias() += zRight * wRight.transpose();
				blocks.cross[gp.strip].noalias() += zLeft * wRight.transpose();
				continue;
			}
			const ZetaFirst z0 = zetaTaylor1LocalAtX(q, left, gp.x, context.activePos, context.m, context.firstLeft.first);
			const ZetaFirst z1 = zetaTaylor1LocalAtX(q, right, gp.x, context.activePos, context.m, context.firstRight.first);
			const MatX6d zeta = (1.0 - gp.lambda) * z0.zeta + gp.lambda * z1.zeta;
			MatX6d weighted = zeta;
			for (int c = 0; c < 6; ++c)
				weighted.col(c) *= gp.weight * massDiag[c];

			const auto zLeft = zeta.topRows(r);
			const auto zRight = zeta.bottomRows(r);
			const auto wLeft = weighted.topRows(r);
			const auto wRight = weighted.bottomRows(r);
			blocks.self[left].noalias() += zLeft * wLeft.transpose();
			blocks.self[right].noalias() += zRight * wRight.transpose();
			blocks.cross[gp.strip].noalias() += zLeft * wRight.transpose();
		}
	}

	template<typename SectionStrains>
	MassBlocks assembleMassBlocksParallel(const SectionStrains &q,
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
											[this, &q, &stripContexts, &massDiag, begin, end]() {
												MassBlocks local = makeEmptyMassBlocks();
												addMassBlockRange(local, q, stripContexts, massDiag, begin, end);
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
		const auto &stripContexts = stripContextsCached(x, q, false);
		if (shouldUseParallelAssembly())
			blocks = assembleMassBlocksParallel(q, stripContexts, massDiag);
		else
			addMassBlockRange(blocks, q, stripContexts, massDiag, 0, gaussPoints.size());
		symmetrizeMassBlocks(blocks);
		return blocks;
	}

	const MassBlocks &assembleFullMassBlocksCached(const VecCoord &x)
	{
		if (!massBlocksCacheValid || !sameCoords(massBlocksCacheX, x)) {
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
