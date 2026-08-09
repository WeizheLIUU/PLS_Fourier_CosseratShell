	using VecCoord = typename CosseratMass<DataTypes>::VecCoord;
	using VecDeriv = typename CosseratMass<DataTypes>::VecDeriv;
	struct ExactGaussStep {
		Mat6d A = Mat6d::Identity();
		Mat6d B = Mat6d::Zero();
	};

	struct RodFirstTrace {
		std::vector<MatX6d> starts;
		std::vector<MatX6d> gaussZeta;
		std::vector<ExactGaussStep> sectionSteps;
		std::vector<ExactGaussStep> gaussSteps;
	};

	using RodFirstTraceCache = std::vector<RodFirstTrace>;
	using RodVelocityCache = std::vector<Eigen::VectorXd>;
	struct RodMotionTrace {
		std::vector<Vec6d> gaussVelocity;
		std::vector<Vec6d> gaussZetaAcceleration;
	};
	using RodMotionTraceCache = std::vector<RodMotionTrace>;

	struct StripAssemblyContext {
		const RodFirstTrace *firstCompactLeft = nullptr;
		const RodFirstTrace *firstCompactRight = nullptr;
	};

	struct MassBlocks {
		std::vector<MatXd> self;
		std::vector<MatXd> cross;
	};

	struct CoupledMassBlocks {
		MassBlocks q;
		MatXd qBase;
		MatXd baseBase;
	};

	struct VelocityContext {
		RodVelocityCache rodVelocities;
		RodMotionTraceCache rodMotion;
		bool hasMotionTrace = false;
	};

	struct ForceTerms {
		Eigen::VectorXd convective;
		Eigen::VectorXd gravity;
	};

	struct TransverseOperators {
		double lambda = 0.0;
		Mat6d left = Mat6d::Identity();
		Mat6d right = Mat6d::Zero();
		Mat6d Aminus = Mat6d::Identity();
		Mat6d Alambda = Mat6d::Identity();
		Mat6d Jinv = Mat6d::Identity();
		Mat6d Jlambda = Mat6d::Identity();
		Mat6d T = Mat6d::Zero();
	};

	unsigned int nRods = 0;
	unsigned int nSections = 0;
		bool closed = true;
	double length = 1.0;
	double radius = 0.05;
	double width = 0.10;
	std::string geometryMode = "cylinder";
	std::vector<double> basePositions;
	std::vector<double> baseRotations;
	double density = 1.0;
	double thickness = 0.01;
	double drillingAlpha = 0.05;
	double massScale = 80.0;
	bool enableConvectiveInertia = true;
	bool enableConsistentGravity = false;
	static constexpr bool strictTransverseSE3 = true;
	bool includeZDot = true;
	bool includeAd = true;
	bool parallelAssembly = true;
	unsigned int parallelAssemblyThreads = 8;
	unsigned int parallelAssemblyMinGaussPoints = 64;
	bool useBaseFrameStatesInAssembly = false;
	bool baseFrameStatesAreIndependent = false;
	bool assembleBaseFrameMass = false;
	std::vector<std::vector<double>> rodXNodes;
	std::vector<Transform> rodBases;
	std::vector<GaussPoint> gaussPoints;
	bool massCacheValid = false;
	VecCoord massCacheX;
	MatXd massCache;
	bool massBlocksCacheValid = false;
	VecCoord massBlocksCacheX;
	MassBlocks massBlocksCache;
	bool coupledMassCacheValid = false;
	VecCoord coupledMassCacheX;
	std::vector<Transform> coupledMassCacheBases;
	CoupledMassBlocks coupledMassCache;
	bool firstStripCacheValid = false;
	VecCoord firstStripCacheX;
	std::vector<StripAssemblyContext> firstStripCache;
	RodFirstTraceCache firstRodTraceCache;
	bool transverseCacheValid = false;
	VecCoord transverseCacheX;
	StartPoses transverseCacheStarts;
	std::vector<std::vector<RodState>> rodGaussStateCache;
	std::vector<Vec6d> transverseLogCache;
	std::vector<TransverseOperators> transverseOperatorCache;

		std::size_t stateEntryCount() const { return static_cast<std::size_t>(nRods) * nSections; }
		std::size_t qSize() const { return stateEntryCount() * 6; }
		Eigen::Index rodDofCount() const { return static_cast<Eigen::Index>(nSections * 6); }
	unsigned int stripCount() const { return closed ? nRods : (nRods > 0 ? nRods - 1 : 0); }

	TransverseOperators transverseOperators(const Vec6d &zeta,
											const double lambda) const
	{
		TransverseOperators result;
		result.lambda = lambda;
		result.Aminus = adjointSE3(inverseTransform(se3Exp(zeta, 1.0)));
		result.Alambda = adjointSE3(inverseTransform(se3Exp(zeta, lambda)));
		result.Jinv = rightJacobianSE3(zeta).inverse();
		result.Jlambda = rightJacobianSE3(lambda * zeta);
		result.T = lambda * result.Jlambda * result.Jinv;
		result.left = result.Alambda - result.T * result.Aminus;
		result.right = result.T;
		return result;
	}

	Vec6d transverseOperatorDotVelocity(const TransverseOperators &base,
										  const Vec6d &zeta,
										  const Vec6d &zetaDot,
										  const Vec6d &etaLeft,
										  const Vec6d &etaRight) const
	{
		const Vec6d relativeVelocity = etaRight - base.Aminus * etaLeft;
		const Vec6d jinvRelative = base.Jinv * relativeVelocity;
		const Vec6d dJinvRelative = -base.Jinv
			* rightJacobianDirectionalActionSE3(zeta, zetaDot, jinvRelative);
		const Vec6d dTRelative = base.lambda * (
			rightJacobianDirectionalActionSE3(
				base.lambda * zeta, base.lambda * zetaDot, jinvRelative)
			+ base.Jlambda * dJinvRelative);
		return Cosserat::shell::adjointExpDirectionalActionSE3(
			zeta, -base.lambda, zetaDot, etaLeft)
			+ dTRelative
			- base.T * Cosserat::shell::adjointExpDirectionalActionSE3(
				zeta, -1.0, zetaDot, etaLeft);
	}

	void prepareTransverseCache(const VecCoord &x, const SectionStrains &q,
								const StartPoses &starts)
	{
		bool sameStarts = transverseCacheStarts.size() == starts.size();
		if (sameStarts) {
			for (std::size_t rod = 0; rod < starts.size() && sameStarts; ++rod) {
				if (transverseCacheStarts[rod].size() != starts[rod].size()) {
					sameStarts = false;
					break;
				}
				for (std::size_t sec = 0; sec < starts[rod].size(); ++sec)
					if (!transverseCacheStarts[rod][sec].R.isApprox(starts[rod][sec].R, 0.0)
						|| !transverseCacheStarts[rod][sec].r.isApprox(starts[rod][sec].r, 0.0)) {
						sameStarts = false;
						break;
					}
				}
		}
		if (transverseCacheValid && sameStarts && Cosserat::shell::sameVec6Coordinates(transverseCacheX, x))
			return;
		transverseLogCache.resize(gaussPoints.size());
		transverseOperatorCache.resize(gaussPoints.size());
		rodGaussStateCache.assign(nRods, std::vector<RodState>(2 * nSections));
		for (unsigned int rod = 0; rod < nRods; ++rod)
			for (unsigned int sec = 0; sec < nSections; ++sec)
				for (unsigned int axial = 0; axial < 2; ++axial) {
					const double alpha = axial == 0
						? 0.21132486540518711775 : 0.78867513459481288225;
					rodGaussStateCache[rod][2 * sec + axial] = rodStateAtSectionS(
						q, starts, rod, sec, alpha * sectionLength(rod, sec));
				}
		for (std::size_t i = 0; i < gaussPoints.size(); ++i) {
			const auto &gp = gaussPoints[i];
			if (i > 0
				&& gaussPoints[i - 1].strip == gp.strip
				&& gaussPoints[i - 1].axialPoint == gp.axialPoint) {
				transverseLogCache[i] = transverseLogCache[i - 1];
			} else {
				const auto [left, right] = stripPair(gp.strip);
				const RodState &stLeft = rodGaussStateCache[left][gp.axialPoint];
				const RodState &stRight = rodGaussStateCache[right][gp.axialPoint];
				transverseLogCache[i] = se3Log(multiply(inverseTransform(stLeft.g), stRight.g));
			}
			transverseOperatorCache[i] = transverseOperators(transverseLogCache[i], gaussPoints[i].lambda);
		}
		transverseCacheX = x;
		transverseCacheStarts = starts;
		transverseCacheValid = true;
	}

	RodState rodStateAtGaussCached(const SectionStrains &q,
								 const StartPoses &starts,
								 const unsigned int rod,
								 const GaussPoint &gp) const
	{
		if (transverseCacheValid
			&& rod < rodGaussStateCache.size()
			&& gp.axialPoint < rodGaussStateCache[rod].size())
			return rodGaussStateCache[rod][gp.axialPoint];
		return rodStateAtSectionS(q, starts, rod, gp.section, localS(gp, rod));
	}

	std::size_t gaussPointIndex(const GaussPoint &gp) const
	{
		return static_cast<std::size_t>(&gp - gaussPoints.data());
	}

	Vec6d transverseLogAtCached(const SectionStrains &q,
									const StartPoses &starts,
									const GaussPoint &gp) const
	{
		const std::size_t index = gaussPointIndex(gp);
		if (transverseCacheValid && index < transverseLogCache.size())
			return transverseLogCache[index];
		return transverseLogAt(q, starts, gp);
	}

	TransverseOperators transverseOperatorsAt(const SectionStrains &q,
											const StartPoses &starts,
											const GaussPoint &gp) const
	{
		const std::size_t index = gaussPointIndex(gp);
		if (transverseCacheValid && index < transverseOperatorCache.size())
			return transverseOperatorCache[index];
		return transverseOperators(transverseLogAt(q, starts, gp), gp.lambda);
	}

	Vec6d transverseLogAt(const SectionStrains &q,
							const StartPoses &starts,
							const GaussPoint &gp) const
	{
		const auto [left, right] = stripPair(gp.strip);
		const RodState stLeft = rodStateAtSectionS(q, starts, left, gp.section, localS(gp, left));
		const RodState stRight = rodStateAtSectionS(q, starts, right, gp.section, localS(gp, right));
		return se3Log(multiply(inverseTransform(stLeft.g), stRight.g));
	}

	void configure(const CosseratMass<DataTypes> &owner)
	{
			nRods = std::max(1u, owner.d_nRods.getValue());
			nSections = std::max(1u, owner.d_nSections.getValue());
			length = static_cast<double>(owner.d_length.getValue());
		radius = static_cast<double>(owner.d_radius.getValue());
		width = static_cast<double>(owner.d_width.getValue());
		geometryMode = owner.d_geometryMode.getValue();
		closed = owner.d_closed.getValue() && !Cosserat::shell::isPlateGeometry(geometryMode);
		const auto &basePosData = owner.d_basePositions.getValue();
		basePositions.assign(basePosData.begin(), basePosData.end());
		const auto &baseRotationData = owner.d_baseRotations.getValue();
		baseRotations.assign(baseRotationData.begin(), baseRotationData.end());
		density = static_cast<double>(owner.d_density.getValue());
		thickness = static_cast<double>(owner.d_shellThickness.getValue());
		drillingAlpha = static_cast<double>(owner.d_drillingAlpha.getValue());
		massScale = static_cast<double>(owner.d_massScale.getValue());
		enableConvectiveInertia = owner.d_enableConvectiveInertia.getValue();
		enableConsistentGravity = owner.d_enableConsistentGravity.getValue();
		includeZDot = owner.d_includeZDot.getValue();
		includeAd = owner.d_includeAd.getValue();
		parallelAssembly = owner.d_parallelAssembly.getValue();
		parallelAssemblyThreads = owner.d_parallelAssemblyThreads.getValue();
		parallelAssemblyMinGaussPoints = owner.d_parallelAssemblyMinGaussPoints.getValue();
		useBaseFrameStatesInAssembly = owner.d_useBaseFrameStatesInAssembly.getValue();
		baseFrameStatesAreIndependent = owner.d_baseFrameStatesAreIndependent.getValue();
		assembleBaseFrameMass = owner.d_assembleBaseFrameMass.getValue();

		const auto axial = Cosserat::shell::makeRodAxialDiscretization(
			nRods, nSections, length, owner.d_rodLengths.getValue());
		rodXNodes = axial.nodes;
		rodBases = Cosserat::shell::makeRodReferenceBases(
			nRods, radius, width, basePositions, baseRotations, geometryMode, closed);
		buildGaussPoints();
		invalidateCaches();
	}

	double sectionLength(const unsigned int rod, const unsigned int sec) const
	{
		const auto &nodes = rodXNodes[std::min<unsigned int>(rod, nRods - 1)];
		return nodes[sec + 1] - nodes[sec];
	}

	double rodLength(const unsigned int rod) const
	{
		const auto &nodes = rodXNodes[std::min<unsigned int>(rod, nRods - 1)];
		return nodes.back() - nodes.front();
	}

	double localS(const GaussPoint &gp, const unsigned int rod) const
	{
		return gp.alpha * sectionLength(rod, gp.section);
	}

	void invalidateCaches()
	{
		massCacheValid = false;
		massCacheX.clear();
		massCache.resize(0, 0);
		massBlocksCacheValid = false;
		massBlocksCacheX.clear();
		massBlocksCache = MassBlocks();
		coupledMassCacheValid = false;
		coupledMassCacheX.clear();
		coupledMassCacheBases.clear();
		coupledMassCache = CoupledMassBlocks();
		firstStripCacheValid = false;
		firstStripCacheX.clear();
		firstStripCache.clear();
		firstRodTraceCache.clear();
		transverseCacheValid = false;
		transverseCacheX.clear();
		transverseCacheStarts.clear();
		rodGaussStateCache.clear();
		transverseLogCache.clear();
		transverseOperatorCache.clear();
		}

	std::size_t baseDofCount() const { return static_cast<std::size_t>(nRods) * 6; }

	std::vector<Transform> currentRodBases(const CosseratMass<DataTypes> &owner,
										   const bool useLinkedBaseStates) const
	{
		return Cosserat::shell::readLinkedRodBases(owner.l_baseFrameStates, rodBases, nRods, useLinkedBaseStates);
	}

	bool hasPerRodBaseState(const CosseratMass<DataTypes> &owner) const
	{
		return Cosserat::shell::hasIndependentRodBaseStates(owner.l_baseFrameStates, nRods);
	}

	bool shouldAssembleBaseMass(const CosseratMass<DataTypes> &owner) const
	{
		return assembleBaseFrameMass
			&& useBaseFrameStatesInAssembly
			&& baseFrameStatesAreIndependent
			&& hasPerRodBaseState(owner);
	}

	Eigen::VectorXd readBaseDeriv(const CosseratMass<DataTypes> &owner,
								  const sofa::core::MechanicalParams *mparams,
								  const bool dx) const
	{
		if (!mparams)
			return Eigen::VectorXd::Zero(static_cast<Eigen::Index>(baseDofCount()));
		return Cosserat::shell::readLinkedBaseValues(
				owner.l_baseFrameStates, nRods,
				[mparams, dx](const auto *state) { return dx ? mparams->readDx(state) : mparams->readV(state); });
	}

	Eigen::VectorXd readBaseForce(const CosseratMass<DataTypes> &owner,
								  const sofa::core::MechanicalParams *mparams) const
	{
		if (!mparams)
			return Eigen::VectorXd::Zero(static_cast<Eigen::Index>(baseDofCount()));
		return Cosserat::shell::readLinkedBaseValues(
				owner.l_baseFrameStates, nRods,
				[mparams](const auto *state) { return mparams->readF(state); });
	}

	void addBaseVectorToMultiVec(const CosseratMass<DataTypes> &owner,
								 sofa::core::MultiVecDerivId id,
								 const Eigen::VectorXd &values,
								 const double factor) const
	{
		Cosserat::shell::addLinkedBaseValues(owner.l_baseFrameStates, nRods, id, values, factor);
	}

	bool canUseFullMassBlocks(const VecCoord &x) const
	{
		return x.size() == stateEntryCount()
			&& nRods >= 2
			&& stripCount() > 0;
	}

	const MatXd &assembleMassCached(const VecCoord &x)
	{
		if (!massCacheValid || !Cosserat::shell::sameVec6Coordinates(massCacheX, x)) {
			if (canUseFullMassBlocks(x))
				massCache = denseMassFromBlocks(assembleFullMassBlocksCached(x));
			else
				massCache = assembleMass(x);
			massCacheX = x;
			massCacheValid = true;
		}
		return massCache;
	}

	std::vector<StripAssemblyContext> buildStripContexts() const
	{
		std::vector<StripAssemblyContext> contexts;
		contexts.reserve(stripCount());
		for (unsigned int strip = 0; strip < stripCount(); ++strip) {
			const auto [left, right] = stripPair(strip);
			StripAssemblyContext context;
			context.firstCompactLeft = &firstRodTraceCache[left];
			context.firstCompactRight = &firstRodTraceCache[right];
			contexts.push_back(std::move(context));
		}
		return contexts;
	}

	template<typename SectionStrains>
	const std::vector<StripAssemblyContext> &
	stripContextsCached(const VecCoord &x,
						 const SectionStrains &q)
	{
		if (!firstStripCacheValid || !Cosserat::shell::sameVec6Coordinates(firstStripCacheX, x)) {
			firstRodTraceCache = buildRodFirstTraceCache(q);
			firstStripCache = buildStripContexts();
			firstStripCacheX = x;
			firstStripCacheValid = true;
		}
		return firstStripCache;
	}
